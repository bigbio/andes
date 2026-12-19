//! Opening Thermo `.raw` files through the hosted .NET runtime and the andes shim: a missing
//! file and a file that is not a `.raw` fail with their own error kinds (no runtime hint), and
//! the metadata probes record nothing for them.
#![cfg(feature = "thermo")]

use std::io::ErrorKind;

fn open_error(path: &std::path::Path) -> std::io::Error {
    match input::ThermoRawReader::open(path) {
        Ok(_) => panic!("{} should not open", path.display()),
        Err(input::ThermoParseError::Open { source, .. }) => source,
    }
}

#[test]
fn a_missing_raw_is_not_found() {
    let dir = tempfile::tempdir().expect("temp dir");
    let path = dir.path().join("missing.raw");
    let err = open_error(&path);
    assert_eq!(err.kind(), ErrorKind::NotFound, "{err}");
    assert!(input::thermo::sample_ms2_meta(&path, 10).is_none());
    let meta = input::thermo::detect_activation_instrument(&path, 64);
    assert_eq!(
        format!("{meta:?}"),
        format!("{:?}", input::acquisition::AcquisitionMetadata::default())
    );
}

#[test]
fn a_file_that_is_not_a_raw_is_invalid_data() {
    let dir = tempfile::tempdir().expect("temp dir");
    let path = dir.path().join("text.raw");
    std::fs::write(&path, "this is not a Thermo raw file\n".repeat(64)).expect("write");
    let err = open_error(&path);
    assert_eq!(err.kind(), ErrorKind::InvalidData, "{err}");
    let message = input::ThermoParseError::Open {
        path: path.display().to_string(),
        source: err,
    }
    .to_string();
    assert!(!message.contains("DOTNET_ROOT"), "{message}");
    assert!(input::thermo::sample_ms2_meta(&path, 10).is_none());
}

#[test]
fn opening_from_many_threads_at_once_starts_one_runtime() {
    let dir = tempfile::tempdir().expect("temp dir");
    let kinds: Vec<ErrorKind> = std::thread::scope(|s| {
        let workers: Vec<_> = (0..8)
            .map(|i| {
                let path = dir.path().join(format!("missing{i}.raw"));
                s.spawn(move || open_error(&path).kind())
            })
            .collect();
        workers
            .into_iter()
            .map(|w| w.join().expect("thread"))
            .collect()
    });
    assert!(kinds.iter().all(|&k| k == ErrorKind::NotFound), "{kinds:?}");
}
