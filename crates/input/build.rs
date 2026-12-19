//! Compiles the Thermo .raw shim (`shim/`) with the .NET SDK when the `thermo` feature is on.
//! The project is copied into `OUT_DIR` and built there, offline, against the RawFileReader
//! assemblies in `shim/lib`; `src/thermo/host.rs` embeds what lands in `OUT_DIR/shim/bin`.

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
