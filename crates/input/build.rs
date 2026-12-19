//! Compiles the Thermo .raw shim (`shim/`) with the .NET SDK when the `thermo` feature is on.
//! The project is copied into `OUT_DIR` and built there, offline, against the RawFileReader
//! assemblies in `shim/lib`; `src/thermo/host.rs` embeds what lands in `OUT_DIR/shim/bin`.
//! The static `nethost` library that locates the runtime is linked from the same SDK's apphost
//! pack (`packs/Microsoft.NETCore.App.Host.<rid>`), so the build fetches nothing.

use std::path::{Path, PathBuf};
use std::process::Command;

/// The shim's project files, copied next to each other for the build.
const PROJECT: &[&str] = &["shim.cs", "shim.csproj", "NuGet.config", "global.json"];

fn main() {
    println!("cargo:rerun-if-changed=build.rs");
    if std::env::var_os("CARGO_FEATURE_THERMO").is_none() {
        return;
    }
    let manifest = PathBuf::from(
        std::env::var_os("CARGO_MANIFEST_DIR").expect("cargo sets CARGO_MANIFEST_DIR"),
    );
    let out = PathBuf::from(std::env::var_os("OUT_DIR").expect("cargo sets OUT_DIR"));
    let shim = manifest.join("shim");
    let lib = shim.join("lib");
    let src = out.join("shim").join("src");
    let bin = out.join("shim").join("bin");
    std::fs::create_dir_all(&src).expect("create the shim build folder");

    for name in PROJECT {
        let from = shim.join(name);
        println!("cargo:rerun-if-changed={}", from.display());
        std::fs::copy(&from, src.join(name))
            .unwrap_or_else(|e| panic!("copy {} into the build folder: {e}", from.display()));
    }
    println!("cargo:rerun-if-changed={}", lib.display());
    for entry in std::fs::read_dir(&lib).expect("read shim/lib").flatten() {
        println!("cargo:rerun-if-changed={}", entry.path().display());
    }

    build(&src, &bin, &lib);
    link_nethost();
}

/// The .NET runtime identifier of the build target, as the SDK's pack folders name it.
fn target_rid() -> String {
    let var = |name: &str| std::env::var(name).unwrap_or_default();
    let (os, arch, env) = (
        var("CARGO_CFG_TARGET_OS"),
        var("CARGO_CFG_TARGET_ARCH"),
        var("CARGO_CFG_TARGET_ENV"),
    );
    let os = match (os.as_str(), env.as_str()) {
        ("linux", "musl") => "linux-musl",
        ("linux", _) => "linux",
        ("macos", _) => "osx",
        ("windows", _) => "win",
        _ => panic!("the `thermo` feature does not support the target OS {os}"),
    };
    let arch = match arch.as_str() {
        "x86_64" => "x64",
        "aarch64" => "arm64",
        _ => panic!("the `thermo` feature does not support the target architecture {arch}"),
    };
    format!("{os}-{arch}")
}

/// The folders of the installed .NET SDKs' roots, from `dotnet --list-sdks`
/// (`8.0.412 [/usr/share/dotnet/sdk]` gives `/usr/share/dotnet`).
fn dotnet_roots() -> Vec<PathBuf> {
    let output = Command::new("dotnet")
        .arg("--list-sdks")
        .env("DOTNET_CLI_TELEMETRY_OPTOUT", "1")
        .env("DOTNET_NOLOGO", "1")
        .output()
        .unwrap_or_else(|e| {
            panic!("the `thermo` feature needs the .NET 8 SDK (`dotnet` on PATH): {e}")
        });
    let mut roots: Vec<PathBuf> = String::from_utf8_lossy(&output.stdout)
        .lines()
        .filter_map(|line| {
            let start = line.find('[')?;
            let end = line.rfind(']')?;
            Path::new(line.get(start + 1..end)?)
                .parent()
                .map(Path::to_path_buf)
        })
        .collect();
    roots.dedup();
    roots
}

/// A pack version folder name as numbers, for ordering (`8.0.18` before `10.0.8`).
fn version_key(name: &str) -> Vec<u64> {
    name.split('-')
        .next()
        .unwrap_or("")
        .split('.')
        .map(|part| part.parse().unwrap_or(0))
        .collect()
}

/// Links the static `nethost` library of the newest apphost pack of the installed SDKs for the
/// build target, with what it needs (`src/thermo/host.rs` declares its locator). On Windows
/// that is `advapi32` (the registry lookup of the install location; `src/thermo/host.rs`
/// excludes `libcmt` for the dynamic C runtime); the library is not bundled into the rlib
/// (`-bundle`), so the final link takes it from the pack folder. Elsewhere the library is
/// linked from a copy in `OUT_DIR`, because the pack folder also holds the shared nethost
/// library, which the macOS linker would take instead. What it needs there is the C++ runtime
/// (`libc++` on macOS, `libstdc++` on Linux) that nethost up to .NET 10 is written against.
fn link_nethost() {
    let rid = target_rid();
    let file = if rid.starts_with("win") {
        "libnethost.lib"
    } else {
        "libnethost.a"
    };
    let mut found: Vec<(Vec<u64>, PathBuf)> = Vec::new();
    for root in dotnet_roots() {
        let pack = root
            .join("packs")
            .join(format!("Microsoft.NETCore.App.Host.{rid}"));
        let Ok(versions) = std::fs::read_dir(&pack) else {
            continue;
        };
        for version in versions.flatten() {
            let native = version.path().join("runtimes").join(&rid).join("native");
            if native.join(file).is_file() {
                let key = version_key(&version.file_name().to_string_lossy());
                found.push((key, native));
            }
        }
    }
    let Some((_, native)) = found.into_iter().max_by(|a, b| a.0.cmp(&b.0)) else {
        panic!(
            "the `thermo` feature links {file} from the .NET SDK's \
             Microsoft.NETCore.App.Host.{rid} pack, and no installed SDK has it"
        );
    };
    println!("cargo:rerun-if-changed={}", native.join(file).display());
    if rid.starts_with("win") {
        println!("cargo:rustc-link-search=native={}", native.display());
        println!("cargo:rustc-link-lib=static:-bundle=libnethost");
        println!("cargo:rustc-link-lib=advapi32");
    } else {
        let out_dir = std::env::var_os("OUT_DIR").expect("cargo sets OUT_DIR");
        let out = PathBuf::from(out_dir).join("nethost");
        std::fs::create_dir_all(&out).expect("create the nethost folder in OUT_DIR");
        std::fs::copy(native.join(file), out.join(file)).expect("copy libnethost.a to OUT_DIR");
        println!("cargo:rustc-link-search=native={}", out.display());
        println!("cargo:rustc-link-lib=static=nethost");
        let cxx = if rid.starts_with("osx") {
            "c++"
        } else {
            "stdc++"
        };
        println!("cargo:rustc-link-lib=dylib={cxx}");
    }
}

fn build(src: &Path, bin: &Path, lib: &Path) {
    let output = Command::new("dotnet")
        .current_dir(src)
        .arg("build")
        .arg(src.join("shim.csproj"))
        .args(["-c", "Release", "-nologo", "-v:minimal", "-nodeReuse:false"])
        .arg("-o")
        .arg(bin)
        .arg("-p:UseSharedCompilation=false")
        .arg(format!("-p:ThermoLib={}", lib.display()))
        .env("DOTNET_CLI_TELEMETRY_OPTOUT", "1")
        .env("DOTNET_NOLOGO", "1")
        .env("MSBUILDDISABLENODEREUSE", "1")
        .output()
        .unwrap_or_else(|e| {
            panic!(
                "the `thermo` feature compiles a .NET shim and needs the .NET 8 SDK \
                 (`dotnet` on PATH): {e}"
            )
        });
    if !output.status.success() {
        panic!(
            "building the Thermo shim with `dotnet build` failed ({}); it needs the .NET 8 \
             SDK.\n{}\n{}",
            output.status,
            String::from_utf8_lossy(&output.stdout),
            String::from_utf8_lossy(&output.stderr)
        );
    }
}
