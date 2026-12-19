//! Hosts the .NET runtime once per process and calls the andes Thermo shim through it: open a
//! .raw file, read a block of scans as one buffer, close the file. The shim and Thermo's
//! RawFileReader assemblies are embedded in the binary and written to a temporary folder.

use std::io;
use std::path::Path;
use std::sync::OnceLock;

use netcorehost::hostfxr::{AssemblyDelegateLoader, FunctionPtr, Hostfxr, ManagedFunctionPtr};
use netcorehost::pdcstr;
use netcorehost::pdcstring::{PdCStr, PdCString, PdUChar};

use super::scan::{decode, indices_below, Failed, RawScan};

macro_rules! shim_file {
    ($name:literal) => {
        (
            $name,
            include_bytes!(concat!(env!("OUT_DIR"), "/shim/bin/", $name)) as &[u8],
        )
    };
}

/// The files the runtime loads: the shim, its dependency and runtime configuration, and
/// Thermo's assemblies, as `build.rs` left them.
const FILES: &[(&str, &[u8])] = &[
    shim_file!("AndesThermo.dll"),
    shim_file!("AndesThermo.deps.json"),
    shim_file!("AndesThermo.runtimeconfig.json"),
    shim_file!("ThermoFisher.CommonCore.Data.dll"),
    shim_file!("ThermoFisher.CommonCore.RawFileReader.dll"),
    shim_file!("ThermoFisher.CommonCore.RandomAccessReaderPlugin.dll"),
    shim_file!("ThermoFisher.CommonCore.BackgroundSubtraction.dll"),
    shim_file!("ThermoFisher.CommonCore.MassPrecisionEstimator.dll"),
    shim_file!("OpenMcdf.dll"),
    shim_file!("OpenMcdf.Extensions.dll"),
];

type OpenFn = extern "system" fn(*const u8, i32) -> i64;
type StatusFn = extern "system" fn(i64) -> i32;
type MessageFn = extern "system" fn(i64, *mut *mut u8) -> i64;
type CountFn = extern "system" fn(i64) -> i32;
type ReadFn = extern "system" fn(i64, i32, i32, i32, i32, *mut *mut u8, *mut i64) -> i32;
type FreeFn = extern "system" fn(*mut u8);
type CloseFn = extern "system" fn(i64);

/// The shim's entry points, and the folder its files were written to.
struct Shim {
    open: OpenFn,
    status: StatusFn,
    message: MessageFn,
    count: CountFn,
    read: ReadFn,
    free: FreeFn,
    close: CloseFn,
    _loader: AssemblyDelegateLoader,
    _files: tempfile::TempDir,
}

static SHIM: OnceLock<Result<Shim, String>> = OnceLock::new();

/// The shim, starting the .NET runtime on the first call; every later call gets the same
/// shim, or the same error.
fn shim() -> io::Result<&'static Shim> {
    match SHIM.get_or_init(start) {
        Ok(shim) => Ok(shim),
        Err(e) => Err(io::Error::other(e.clone())),
    }
}

fn start() -> Result<Shim, String> {
    let files = tempfile::Builder::new()
        .prefix("andes-thermo-")
        .tempdir()
        .map_err(|e| format!("cannot create a folder for the Thermo reader assemblies: {e}"))?;
    for (name, bytes) in FILES {
        std::fs::write(files.path().join(name), bytes)
            .map_err(|e| format!("cannot write the Thermo reader assembly {name}: {e}"))?;
    }
    let hostfxr = hostfxr_path()
        .and_then(|path| Hostfxr::load_from_path(path).map_err(|e| e.to_string()))
        .map_err(|e| format!("cannot load the .NET host (hostfxr): {e}"))?;
    let config = pd_path(&files.path().join("AndesThermo.runtimeconfig.json"))?;
    let context = hostfxr
        .initialize_for_runtime_config(config)
        .map_err(|e| format!("cannot start the .NET 8 runtime: {e}"))?;
    let assembly = pd_path(&files.path().join("AndesThermo.dll"))?;
    let loader = context
        .get_delegate_loader_for_assembly(assembly)
        .map_err(|e| format!("cannot load the Thermo reader shim: {e}"))?;
    Ok(Shim {
        open: function::<OpenFn>(&loader, pdcstr!("Open"))?,
        status: function::<StatusFn>(&loader, pdcstr!("Status"))?,
        message: function::<MessageFn>(&loader, pdcstr!("Message"))?,
        count: function::<CountFn>(&loader, pdcstr!("Count"))?,
        read: function::<ReadFn>(&loader, pdcstr!("ReadScans"))?,
        free: function::<FreeFn>(&loader, pdcstr!("Free"))?,
        close: function::<CloseFn>(&loader, pdcstr!("Close"))?,
        _loader: loader,
        _files: files,
    })
}

extern "system" {
    /// nethost's locator of the hostfxr library (`nethost.h`), from the static nethost library
    /// that build.rs links from the .NET SDK. `buffer_size` is in characters, the terminating
    /// nul included; a null `parameters` locates hostfxr as an app started by `dotnet` would.
    fn get_hostfxr_path(
        buffer: *mut PdUChar,
        buffer_size: *mut usize,
        parameters: *const std::ffi::c_void,
    ) -> i32;
}

/// The status nethost returns when the buffer is too small; `buffer_size` then holds the size
/// it needs.
const HOST_API_BUFFER_TOO_SMALL: i32 = 0x8000_8098_u32 as i32;

/// The path of the hostfxr library of the installed .NET runtime, as nethost locates it.
fn hostfxr_path() -> Result<std::ffi::OsString, String> {
    let mut buffer: Vec<PdUChar> = vec![0; 4096];
    for _ in 0..2 {
        let mut size = buffer.len();
        let status =
            unsafe { get_hostfxr_path(buffer.as_mut_ptr(), &mut size, std::ptr::null()) };
        if status == HOST_API_BUFFER_TOO_SMALL && size > buffer.len() {
            buffer.resize(size, 0);
            continue;
        }
        if status != 0 {
            return Err(format!("nethost found no .NET runtime (status {status:#x})"));
        }
        let path = buffer.get(..size).ok_or("nethost returned a path past its buffer")?;
        return PdCStr::from_slice_with_nul(path)
            .map(|p| p.to_os_string())
            .map_err(|e| format!("nethost returned an unterminated path: {e}"));
    }
    Err("nethost kept asking for a larger buffer".to_string())
}

fn pd_path(path: &Path) -> Result<PdCString, String> {
    PdCString::from_os_str(path.as_os_str())
        .map_err(|e| format!("unusable path {}: {e}", path.display()))
}

fn function<F: ManagedFunctionPtr + FunctionPtr<Managed = F>>(
    loader: &AssemblyDelegateLoader,
    name: &PdCStr,
) -> Result<F, String> {
    loader
        .get_function_with_unmanaged_callers_only::<F>(
            pdcstr!("AndesThermo.Exports, AndesThermo"),
            name,
        )
        .map(|f| *f)
        .map_err(|e| format!("the Thermo reader shim has no usable {name}: {e}"))
}

impl Shim {
    /// Copies and frees a native buffer the shim handed over. The shim allocated `data` with
    /// room for at least `len` bytes, wrote them and passed ownership; it is freed once, by the
    /// shim's own allocator.
    fn take(&self, data: *mut u8, len: i64) -> Vec<u8> {
        if data.is_null() {
            return Vec::new();
        }
        let n = usize::try_from(len).unwrap_or(0);
        let bytes = unsafe { std::slice::from_raw_parts(data, n) }.to_vec();
        (self.free)(data);
        bytes
    }

    fn message(&self, id: i64) -> String {
        let mut data = std::ptr::null_mut();
        let len = (self.message)(id, &mut data);
        String::from_utf8_lossy(&self.take(data, len))
            .trim()
            .to_string()
    }
}

/// One open .raw file in the shim. Reads through different handles may run on different
/// threads at once: each read takes its own Thermo accessor.
pub(crate) struct Handle {
    id: i64,
    len: usize,
    shim: &'static Shim,
}

impl Handle {
    /// Opens `path`: a missing file is `NotFound`, a file that is not a .raw `InvalidData`,
    /// a runtime that cannot start (or any other failure) `Other`.
    pub(crate) fn open(path: &Path) -> io::Result<Self> {
        let shim = shim()?;
        let text = path.to_string_lossy();
        let n = i32::try_from(text.len()).map_err(|_| io::Error::other("path too long"))?;
        let id = (shim.open)(text.as_ptr(), n);
        if id == 0 {
            return Err(io::Error::other(
                "the Thermo reader shim could not register the file",
            ));
        }
        let mut handle = Handle { id, len: 0, shim };
        match (shim.status)(id) {
            0 => {}
            1 => return Err(io::Error::new(io::ErrorKind::NotFound, "File not found")),
            2 => {
                return Err(io::Error::new(
                    io::ErrorKind::InvalidData,
                    format!(
                        "File does not appear to be a valid RAW file. {}",
                        shim.message(id)
                    ),
                ))
            }
            _ => {
                return Err(io::Error::other(format!(
                    "An unknown error occurred {}",
                    shim.message(id)
                )))
            }
        }
        handle.len = usize::try_from((shim.count)(id)).unwrap_or(0);
        Ok(handle)
    }

    /// The number of scans in the file.
    pub(crate) fn len(&self) -> usize {
        self.len
    }

    /// The scans at up to `count` indices from `first`, `stride` apart, in that order, with
    /// what `flags` asks for besides their metadata; indices past the last scan are left out.
    pub(crate) fn read(
        &self,
        first: usize,
        count: usize,
        stride: usize,
        flags: i32,
    ) -> io::Result<Vec<Result<RawScan, Failed>>> {
        let n = indices_below(first, count, stride, self.len);
        if n == 0 {
            return Ok(Vec::new());
        }
        let as_i32 =
            |v: usize| i32::try_from(v).map_err(|_| io::Error::other("scan index too large"));
        let mut data = std::ptr::null_mut();
        let mut len = 0i64;
        let status = (self.shim.read)(
            self.id,
            as_i32(first)?,
            as_i32(n)?,
            as_i32(stride.max(1))?,
            flags,
            &mut data,
            &mut len,
        );
        let bytes = read_result(status, self.shim.take(data, len))?;
        decode(&bytes).map_err(|e| io::Error::new(io::ErrorKind::InvalidData, e.to_string()))
    }
}

/// The scan records of a `ReadScans` call that returned `status` with `bytes`, or, for a
/// nonzero status, the error that carries the shim's message in `bytes`.
fn read_result(status: i32, bytes: Vec<u8>) -> io::Result<Vec<u8>> {
    if status == 0 {
        return Ok(bytes);
    }
    let message = String::from_utf8_lossy(&bytes);
    let message = match message.trim() {
        "" => "no reason given",
        text => text,
    };
    Err(io::Error::other(format!(
        "the Thermo reader shim failed to read scans: {message}"
    )))
}

impl Drop for Handle {
    fn drop(&mut self) {
        (self.shim.close)(self.id);
    }
}

#[cfg(test)]
mod tests {
    use super::read_result;

    #[test]
    fn a_failed_read_reports_the_shim_message() {
        let e = read_result(-1, b"Scan 17 is corrupt.".to_vec()).unwrap_err();
        assert!(e.to_string().ends_with(": Scan 17 is corrupt."), "{e}");
        let e = read_result(-1, Vec::new()).unwrap_err();
        assert!(e.to_string().ends_with(": no reason given"), "{e}");
        assert_eq!(read_result(0, vec![1, 2]).unwrap(), vec![1, 2]);
        assert_eq!(read_result(0, Vec::new()).unwrap(), Vec::<u8>::new());
    }
}
