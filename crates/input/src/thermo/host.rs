//! Hosts the .NET runtime once per process and calls the andes Thermo shim through it: open a
//! .raw file, read a block of scans as one buffer, close the file. The shim and Thermo's
//! RawFileReader assemblies are embedded in the binary and written once to a folder of the
//! temporary directory (`set_assembly_dir`, else the system's) named after their contents,
//! which every later process reuses.

use std::io;
use std::path::{Path, PathBuf};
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

/// The shim's entry points.
struct Shim {
    open: OpenFn,
    status: StatusFn,
    message: MessageFn,
    count: CountFn,
    read: ReadFn,
    free: FreeFn,
    close: CloseFn,
    _loader: AssemblyDelegateLoader,
}

static SHIM: OnceLock<Result<Shim, String>> = OnceLock::new();

static ASSEMBLY_DIR: OnceLock<PathBuf> = OnceLock::new();

/// Makes `dir` the first choice for the folder of the reader assemblies, before the system's
/// temporary directory. The first call of a process counts, before its first .raw is opened:
/// the assemblies are loaded once per process.
pub fn set_assembly_dir(dir: &Path) {
    let _ = ASSEMBLY_DIR.set(dir.to_path_buf());
}

/// The folder the runtime loads the shim from: in `chosen`, created when missing, or in
/// `system` when there is no choice or the chosen directory cannot be used.
fn assembly_folder(chosen: Option<&Path>, system: &Path) -> Result<PathBuf, String> {
    let Some(dir) = chosen else {
        return files_dir(system);
    };
    let refused = match std::fs::create_dir_all(dir) {
        Ok(()) => match files_dir(dir) {
            Ok(files) => return Ok(files),
            Err(e) => e,
        },
        Err(e) => format!("cannot create the directory {}: {e}", dir.display()),
    };
    let files = files_dir(system).map_err(|e| format!("{refused}; {e}"))?;
    log::info!(
        target: "input",
        "the Thermo reader assemblies load from {}, not from --temp-dir: {refused}",
        files.display()
    );
    Ok(files)
}

/// The shim, starting the .NET runtime on the first call; every later call gets the same
/// shim, or the same error.
fn shim() -> io::Result<&'static Shim> {
    match SHIM.get_or_init(start) {
        Ok(shim) => Ok(shim),
        Err(e) => Err(io::Error::other(e.clone())),
    }
}

/// The 64-bit FNV-1a hash of every embedded file's name, length and bytes: the same for every
/// binary with the same shim build, and on every platform.
fn files_key() -> u64 {
    let mut hash: u64 = 0xcbf2_9ce4_8422_2325;
    let mut eat = |bytes: &[u8]| {
        for &b in bytes {
            hash ^= u64::from(b);
            hash = hash.wrapping_mul(0x0000_0100_0000_01b3);
        }
    };
    for (name, bytes) in FILES {
        eat(name.as_bytes());
        eat(&[0]);
        eat(&(bytes.len() as u64).to_le_bytes());
        eat(bytes);
    }
    hash
}

/// The owner a reused folder must have: the user id of a folder this process created, on Unix,
/// where the temporary directory is shared by all users; on Windows it is per user already.
#[cfg(unix)]
fn owner(created: &Path) -> io::Result<Option<u32>> {
    use std::os::unix::fs::MetadataExt;
    Ok(Some(std::fs::metadata(created)?.uid()))
}

#[cfg(not(unix))]
fn owner(_created: &Path) -> io::Result<Option<u32>> {
    Ok(None)
}

/// The name of the folder of this shim build in the temporary directory, with the user id
/// when there is one.
fn stable_name(owner: Option<u32>) -> String {
    match owner {
        Some(uid) => format!("andes-thermo-{:016x}-{uid}", files_key()),
        None => format!("andes-thermo-{:016x}", files_key()),
    }
}

/// Whether `dir` holds exactly the embedded files and, on Unix, is a real folder of `owner`
/// that nobody else can write to, so that what the runtime loads from it is what was verified.
fn usable(dir: &Path, owner: Option<u32>) -> bool {
    let Ok(meta) = std::fs::symlink_metadata(dir) else {
        return false;
    };
    if !meta.is_dir() {
        return false;
    }
    #[cfg(unix)]
    {
        use std::os::unix::fs::MetadataExt;
        if owner.is_some_and(|uid| uid != meta.uid()) || meta.mode() & 0o022 != 0 {
            return false;
        }
    }
    #[cfg(not(unix))]
    let _ = owner;
    FILES
        .iter()
        .all(|(name, bytes)| std::fs::read(dir.join(name)).is_ok_and(|b| b == *bytes))
}

/// The temporary directory with every symbolic link resolved, on Unix, so that the folder
/// that is checked is the one written to and loaded from.
#[cfg(unix)]
fn resolved(temp: &Path) -> Result<PathBuf, String> {
    std::fs::canonicalize(temp)
        .map_err(|e| format!("cannot resolve the temporary directory {}: {e}", temp.display()))
}

#[cfg(not(unix))]
fn resolved(temp: &Path) -> Result<PathBuf, String> {
    Ok(temp.to_path_buf())
}

/// Refuses, on Unix, a resolved temporary directory where another user could replace a
/// verified assembly folder before the runtime loads from it: the directory or one of the
/// folders above it is writable by other users without the sticky bit, or belongs to a user
/// other than `owner` and root.
#[cfg(unix)]
fn check_temp(temp: &Path, owner: Option<u32>) -> Result<(), String> {
    use std::os::unix::fs::MetadataExt;
    for dir in temp.ancestors() {
        let meta = std::fs::symlink_metadata(dir)
            .map_err(|e| format!("cannot read the folder {}: {e}", dir.display()))?;
        let mode = meta.mode();
        let shared = mode & 0o022 != 0 && mode & 0o1000 == 0;
        let foreign = meta.uid() != 0 && owner.is_some_and(|uid| uid != meta.uid());
        if shared || foreign {
            return Err(format!(
                "{} {}, so another user could replace the Thermo reader assemblies in the \
                 temporary directory {}; pass --temp-dir with a directory whose folders only you \
                 or root can change, or that has the sticky bit",
                dir.display(),
                if shared {
                    "is writable by other users and has no sticky bit"
                } else {
                    "belongs to another user"
                },
                temp.display()
            ));
        }
    }
    Ok(())
}

#[cfg(not(unix))]
fn check_temp(_temp: &Path, _owner: Option<u32>) -> Result<(), String> {
    Ok(())
}

/// The folder the runtime loads the shim from, in `temp`: the folder of this shim build when
/// an earlier process left it intact; else the files are written to a new folder of this
/// process, which is renamed to the build's folder. When another process renamed its own
/// first, that one is used and this one removed (no process has loaded from it). A folder
/// that is in the way but not usable is left alone, and this process loads from its own.
/// Nothing that a running process may have loaded is ever deleted or overwritten.
fn files_dir(temp: &Path) -> Result<PathBuf, String> {
    let temp = resolved(temp)?;
    let temp = temp.as_path();
    let staging = tempfile::Builder::new()
        .prefix("andes-thermo-new-")
        .tempdir_in(temp)
        .map_err(|e| format!("cannot create a folder for the Thermo reader assemblies: {e}"))?;
    let owner = owner(staging.path())
        .map_err(|e| format!("cannot read the Thermo reader assembly folder: {e}"))?;
    check_temp(temp, owner)?;
    let dir = temp.join(stable_name(owner));
    if usable(&dir, owner) {
        return Ok(dir);
    }
    for (name, bytes) in FILES {
        std::fs::write(staging.path().join(name), bytes)
            .map_err(|e| format!("cannot write the Thermo reader assembly {name}: {e}"))?;
    }
    let staged = staging.keep();
    match std::fs::rename(&staged, &dir) {
        Ok(()) => Ok(dir),
        Err(_) if usable(&dir, owner) => {
            let _ = std::fs::remove_dir_all(&staged);
            Ok(dir)
        }
        Err(e) => {
            log::debug!(
                target: "input",
                "{} is not usable ({e}); the Thermo reader assemblies load from {}",
                dir.display(),
                staged.display()
            );
            Ok(staged)
        }
    }
}

fn start() -> Result<Shim, String> {
    let files = assembly_folder(
        ASSEMBLY_DIR.get().map(PathBuf::as_path),
        &std::env::temp_dir(),
    )?;
    let hostfxr = hostfxr_path()
        .and_then(|path| Hostfxr::load_from_path(path).map_err(|e| e.to_string()))
        .map_err(|e| format!("cannot load the .NET host (hostfxr): {e}"))?;
    let config = pd_path(&files.join("AndesThermo.runtimeconfig.json"))?;
    let context = hostfxr
        .initialize_for_runtime_config(config)
        .map_err(|e| format!("cannot start the .NET 8 runtime: {e}"))?;
    let assembly = pd_path(&files.join("AndesThermo.dll"))?;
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
    })
}

#[cfg_attr(
    all(target_env = "msvc", not(target_feature = "crt-static")),
    link(name = "/NODEFAULTLIB:libcmt", kind = "dylib", modifiers = "+verbatim")
)]
extern "C" {}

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
        let status = unsafe { get_hostfxr_path(buffer.as_mut_ptr(), &mut size, std::ptr::null()) };
        if status == HOST_API_BUFFER_TOO_SMALL && size > buffer.len() {
            buffer.resize(size, 0);
            continue;
        }
        if status != 0 {
            return Err(format!(
                "nethost found no .NET runtime (status {status:#x})"
            ));
        }
        let path = buffer
            .get(..size)
            .ok_or("nethost returned a path past its buffer")?;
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
    use super::{
        assembly_folder, files_dir, owner, read_result, resolved, stable_name, usable, FILES,
    };

    #[test]
    fn the_assembly_folder_is_written_once_and_reused_by_later_and_concurrent_starts() {
        let temp = tempfile::tempdir().expect("temp dir");
        let dirs: Vec<_> = std::thread::scope(|s| {
            let workers: Vec<_> = (0..8).map(|_| s.spawn(|| files_dir(temp.path()))).collect();
            workers
                .into_iter()
                .map(|w| w.join().expect("thread").expect("folder"))
                .collect()
        });
        let first = &dirs[0];
        assert!(dirs.iter().all(|d| d == first), "{dirs:?}");
        assert_eq!(files_dir(temp.path()).expect("folder"), *first);
        let owner = owner(temp.path()).expect("owner");
        let base = resolved(temp.path()).expect("resolve");
        assert_eq!(*first, base.join(stable_name(owner)));
        assert!(usable(first, owner));
        let left: Vec<_> = std::fs::read_dir(temp.path())
            .expect("list")
            .flatten()
            .map(|e| e.file_name())
            .collect();
        assert_eq!(left.len(), 1, "staging folders left behind: {left:?}");
    }

    #[test]
    fn a_folder_with_a_changed_file_is_not_reused_or_touched() {
        let temp = tempfile::tempdir().expect("temp dir");
        let owner = owner(temp.path()).expect("owner");
        let dir = resolved(temp.path()).expect("resolve").join(stable_name(owner));
        std::fs::create_dir(&dir).expect("create");
        #[cfg(unix)]
        {
            use std::os::unix::fs::PermissionsExt;
            std::fs::set_permissions(&dir, std::fs::Permissions::from_mode(0o700)).expect("mode");
        }
        for (name, bytes) in FILES {
            std::fs::write(dir.join(name), bytes).expect("write");
        }
        assert!(usable(&dir, owner));
        std::fs::write(dir.join(FILES[0].0), b"changed").expect("write");
        assert!(!usable(&dir, owner));
        let used = files_dir(temp.path()).expect("folder");
        assert_ne!(used, dir);
        assert!(usable(&used, owner));
        assert_eq!(
            std::fs::read(dir.join(FILES[0].0)).expect("read"),
            b"changed"
        );
    }

    #[cfg(unix)]
    #[test]
    fn a_temporary_directory_and_its_parents_others_can_write_need_the_sticky_bit() {
        use std::os::unix::fs::PermissionsExt;
        let temp = tempfile::tempdir().expect("temp dir");
        let mode = |m| std::fs::set_permissions(temp.path(), std::fs::Permissions::from_mode(m));
        mode(0o777).expect("mode");
        let err = files_dir(temp.path()).expect_err("shared without sticky bit");
        assert!(err.contains("no sticky bit"), "{err}");
        assert!(err.contains("--temp-dir"), "{err}");
        assert_eq!(std::fs::read_dir(temp.path()).expect("list").count(), 0);
        let inner = temp.path().join("inner");
        std::fs::create_dir(&inner).expect("create");
        std::fs::set_permissions(&inner, std::fs::Permissions::from_mode(0o700)).expect("mode");
        let err = files_dir(&inner).expect_err("private folder under a shared parent");
        assert!(err.contains("no sticky bit"), "{err}");
        let link = temp.path().join("link");
        std::os::unix::fs::symlink(&inner, &link).expect("symlink");
        mode(0o700).expect("mode");
        let used = files_dir(&link).expect("folder through a link");
        assert!(used.starts_with(resolved(&inner).expect("resolve")), "{used:?}");
        mode(0o1777).expect("mode");
        assert!(files_dir(temp.path()).is_ok());
    }

    #[test]
    fn a_chosen_directory_is_created_and_used_before_the_system_one() {
        let temp = tempfile::tempdir().expect("temp dir");
        let system = temp.path().join("system");
        std::fs::create_dir(&system).expect("create");
        let chosen = temp.path().join("scratch").join("run");
        let used = assembly_folder(Some(&chosen), &system).expect("folder");
        assert!(
            used.starts_with(resolved(&chosen).expect("resolve")),
            "{used:?}"
        );
        assert_eq!(std::fs::read_dir(&system).expect("list").count(), 0);
        let used = assembly_folder(None, &system).expect("folder");
        assert!(
            used.starts_with(resolved(&system).expect("resolve")),
            "{used:?}"
        );
        let file = temp.path().join("file");
        std::fs::write(&file, b"x").expect("write");
        let used = assembly_folder(Some(&file), &system).expect("folder");
        assert!(
            used.starts_with(resolved(&system).expect("resolve")),
            "{used:?}"
        );
    }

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
