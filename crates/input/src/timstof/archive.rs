use std::fs::File;
use std::io::{BufReader, Read, Seek, SeekFrom};
use std::path::{Path, PathBuf};

#[derive(Debug, thiserror::Error)]
pub enum DArchiveError {
    #[error("cannot read the archive '{path}': {message}")]
    Corrupt { path: String, message: String },
    #[error("cannot unpack '{path}' into '{dir}': {source}")]
    Io {
        path: String,
        dir: String,
        source: std::io::Error,
    },
    #[error(
        "the archive '{path}' holds no Bruker .d run folder (no folder with analysis.tdf \
         and analysis.tdf_bin within eight folder levels)"
    )]
    NoRun { path: String },
    #[error("the archive '{path}' holds a symbolic link ('{entry}'); links are not unpacked")]
    Symlink { path: String, entry: String },
    #[error("the archive '{path}' holds {count} Bruker .d run folders; archive one run per file")]
    SeveralRuns { path: String, count: usize },
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum DArchiveKind {
    Zip,
    Tar,
    TarGz,
}

const SUFFIXES: [(&str, DArchiveKind); 5] = [
    (".d.tar.gz", DArchiveKind::TarGz),
    (".d.zip", DArchiveKind::Zip),
    (".d.tar", DArchiveKind::Tar),
    (".d.tgz", DArchiveKind::TarGz),
    (".d.gz", DArchiveKind::TarGz),
];

pub fn d_archive_kind(path: &Path) -> Option<(DArchiveKind, String)> {
    let name = path.file_name()?.to_str()?;
    let lower = name.to_ascii_lowercase();
    SUFFIXES.iter().find_map(|(suffix, kind)| {
        if !lower.ends_with(suffix) {
            return None;
        }
        let run = name.get(..name.len() - suffix.len())?;
        (!run.is_empty()).then(|| (*kind, run.to_string()))
    })
}

/// Unpacks an archived run into `dir`. What is written is bounded by what the archive says it
/// holds: a zip entry by its declared size, and a zip whose entries claim more stored bytes than
/// the file has (entries that share data) is refused; a tar entry by its header, and a sparse
/// entry, which expands without stored bytes, is refused.
pub fn unpack_d_archive(archive: &Path, dir: &Path) -> Result<PathBuf, DArchiveError> {
    let corrupt = |message: String| DArchiveError::Corrupt {
        path: archive.display().to_string(),
        message,
    };
    let io = |target: &Path, source: std::io::Error| DArchiveError::Io {
        path: archive.display().to_string(),
        dir: target.display().to_string(),
        source,
    };
    let (kind, run) = d_archive_kind(archive).ok_or_else(|| {
        corrupt("not a .d.zip, .d.tar, .d.tar.gz, .d.tgz or .d.gz file name".into())
    })?;
    let staging = dir.join(format!("{run}.d.unpack"));
    std::fs::create_dir_all(&staging).map_err(|e| io(&staging, e))?;
    let file = File::open(archive).map_err(|e| io(&staging, e))?;
    let archive_len = file.metadata().map_err(|e| io(&staging, e))?.len();
    match kind {
        DArchiveKind::Zip => {
            let mut zip = zip::ZipArchive::new(BufReader::new(file))
                .map_err(|e| corrupt(format!("not a readable zip archive ({e})")))?;
            let mut stored = 0u64;
            for i in 0..zip.len() {
                let entry = zip
                    .by_index_raw(i)
                    .map_err(|e| corrupt(format!("not a readable zip archive ({e})")))?;
                if entry.is_symlink() {
                    return Err(DArchiveError::Symlink {
                        path: archive.display().to_string(),
                        entry: entry_name(entry.name()),
                    });
                }
                stored = stored.saturating_add(entry.compressed_size());
            }
            if stored > archive_len {
                return Err(corrupt(format!(
                    "its entries claim {stored} stored bytes, but the file has {archive_len}"
                )));
            }
            unpack_zip(&mut zip, &staging, archive)?;
        }
        DArchiveKind::Tar => unpack_tar(BufReader::new(file), &staging, archive)?,
        DArchiveKind::TarGz => {
            let mut file = file;
            let mut magic = [0u8; 2];
            let gz = file.read_exact(&mut magic).is_ok() && magic == [0x1f, 0x8b];
            if !gz {
                return Err(corrupt("not a gzip file".into()));
            }
            file.seek(SeekFrom::Start(0)).map_err(|e| io(&staging, e))?;
            let decoder = flate2::read::MultiGzDecoder::new(BufReader::new(file));
            unpack_tar(decoder, &staging, archive)?;
        }
    }
    let mut runs = Vec::new();
    find_run_folders(&staging, 0, &mut runs);
    let found = match runs.len() {
        0 => {
            return Err(DArchiveError::NoRun {
                path: archive.display().to_string(),
            })
        }
        1 => runs.pop().expect("one run"),
        count => {
            return Err(DArchiveError::SeveralRuns {
                path: archive.display().to_string(),
                count,
            })
        }
    };
    let target = dir.join(format!("{run}.d"));
    std::fs::rename(&found, &target).map_err(|e| io(&target, e))?;
    Ok(target)
}

/// A zip entry's name for messages; zip 9 validates the name's encoding, so an unreadable name
/// is shown as such.
fn entry_name(name: Result<std::borrow::Cow<'_, str>, zip::result::ZipError>) -> String {
    name.map_or_else(
        |_| String::from("<unreadable entry name>"),
        |n| n.into_owned(),
    )
}

fn unpack_zip<R: Read + Seek>(
    zip: &mut zip::ZipArchive<R>,
    dir: &Path,
    archive: &Path,
) -> Result<(), DArchiveError> {
    let corrupt = |message: String| DArchiveError::Corrupt {
        path: archive.display().to_string(),
        message,
    };
    let io = |target: &Path, source: std::io::Error| DArchiveError::Io {
        path: archive.display().to_string(),
        dir: target.display().to_string(),
        source,
    };
    for i in 0..zip.len() {
        let mut entry = zip
            .by_index(i)
            .map_err(|e| corrupt(format!("zip entry could not be extracted ({e})")))?;
        let Some(rel) = entry.enclosed_name() else {
            return Err(corrupt(format!(
                "zip entry '{}' points outside the archive folder",
                entry_name(entry.name())
            )));
        };
        let out = dir.join(rel);
        if entry.is_dir() {
            std::fs::create_dir_all(&out).map_err(|e| io(&out, e))?;
            continue;
        }
        if let Some(parent) = out.parent() {
            std::fs::create_dir_all(parent).map_err(|e| io(parent, e))?;
        }
        let mut file = File::create(&out).map_err(|e| io(&out, e))?;
        let declared = entry.size();
        let written = std::io::copy(
            &mut entry.by_ref().take(declared.saturating_add(1)),
            &mut file,
        )
        .map_err(|e| {
            corrupt(format!(
                "zip entry '{}' could not be extracted ({e})",
                entry_name(entry.name())
            ))
        })?;
        if written > declared {
            return Err(corrupt(format!(
                "zip entry '{}' holds more than its declared {declared} bytes",
                entry_name(entry.name())
            )));
        }
    }
    Ok(())
}

fn unpack_tar<R: Read>(reader: R, dir: &Path, archive: &Path) -> Result<(), DArchiveError> {
    let corrupt = |e: std::io::Error| DArchiveError::Corrupt {
        path: archive.display().to_string(),
        message: format!("not a readable tar archive ({e})"),
    };
    let mut tar = tar::Archive::new(reader);
    for entry in tar.entries().map_err(corrupt)? {
        let mut entry = entry.map_err(corrupt)?;
        if entry.header().entry_type().is_symlink() {
            return Err(DArchiveError::Symlink {
                path: archive.display().to_string(),
                entry: entry
                    .path()
                    .map(|p| p.display().to_string())
                    .unwrap_or_default(),
            });
        }
        if entry.header().entry_type().is_gnu_sparse() {
            return Err(DArchiveError::Corrupt {
                path: archive.display().to_string(),
                message: format!(
                    "the tar entry '{}' is a sparse file, which is not unpacked; archive the run \
                     without tar's --sparse",
                    entry
                        .path()
                        .map(|p| p.display().to_string())
                        .unwrap_or_default()
                ),
            });
        }
        entry.unpack_in(dir).map_err(corrupt)?;
    }
    Ok(())
}

const MAX_DEPTH: usize = 8;

fn is_run_folder(dir: &Path) -> bool {
    dir.join("analysis.tdf").is_file() && dir.join("analysis.tdf_bin").is_file()
}

fn find_run_folders(dir: &Path, depth: usize, out: &mut Vec<PathBuf>) {
    if is_run_folder(dir) {
        out.push(dir.to_path_buf());
        return;
    }
    if depth >= MAX_DEPTH {
        return;
    }
    let Ok(entries) = std::fs::read_dir(dir) else {
        return;
    };
    let mut subdirs: Vec<PathBuf> = entries
        .filter_map(|e| e.ok().map(|e| e.path()))
        .filter(|p| p.is_dir() && p.file_name().is_some_and(|n| n != "__MACOSX"))
        .collect();
    subdirs.sort();
    for sub in subdirs {
        find_run_folders(&sub, depth + 1, out);
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::io::Write;

    const RUN_FILES: [(&str, &[u8]); 2] =
        [("analysis.tdf", b"sqlite"), ("analysis.tdf_bin", b"frames")];

    fn tar_bytes(prefix: &str) -> Vec<u8> {
        let mut builder = tar::Builder::new(Vec::new());
        for (name, data) in RUN_FILES {
            let mut header = tar::Header::new_gnu();
            header.set_size(data.len() as u64);
            header.set_mode(0o644);
            header.set_cksum();
            builder
                .append_data(&mut header, format!("{prefix}{name}"), data)
                .unwrap();
        }
        builder.into_inner().unwrap()
    }

    fn gzip(bytes: &[u8]) -> Vec<u8> {
        let mut enc = flate2::write::GzEncoder::new(Vec::new(), flate2::Compression::fast());
        enc.write_all(bytes).unwrap();
        enc.finish().unwrap()
    }

    fn zip_bytes(prefix: &str) -> Vec<u8> {
        let mut w = zip::ZipWriter::new(std::io::Cursor::new(Vec::new()));
        let opts = zip::write::SimpleFileOptions::default()
            .compression_method(zip::CompressionMethod::Deflated);
        for (name, data) in RUN_FILES {
            w.start_file(format!("{prefix}{name}"), opts).unwrap();
            w.write_all(data).unwrap();
        }
        w.finish().unwrap().into_inner()
    }

    fn unpack(name: &str, bytes: &[u8]) -> (tempfile::TempDir, Result<PathBuf, DArchiveError>) {
        let tmp = tempfile::tempdir().unwrap();
        let archive = tmp.path().join(name);
        std::fs::write(&archive, bytes).unwrap();
        let out = tmp.path().join("out");
        std::fs::create_dir(&out).unwrap();
        let r = unpack_d_archive(&archive, &out);
        (tmp, r)
    }

    fn assert_run(r: &Result<PathBuf, DArchiveError>, run: &str) {
        let dir = r.as_ref().expect("unpacked");
        assert_eq!(
            dir.file_name().unwrap().to_str().unwrap(),
            format!("{run}.d")
        );
        assert_eq!(
            std::fs::read(dir.join("analysis.tdf_bin")).unwrap(),
            b"frames"
        );
        assert!(is_run_folder(dir));
    }

    #[test]
    fn archive_kinds_come_from_the_file_name() {
        let k = |n: &str| d_archive_kind(Path::new(n));
        assert_eq!(k("/x/A.d.zip"), Some((DArchiveKind::Zip, "A".into())));
        assert_eq!(k("A.D.ZIP"), Some((DArchiveKind::Zip, "A".into())));
        assert_eq!(k("A.d.tar"), Some((DArchiveKind::Tar, "A".into())));
        assert_eq!(k("A.d.tar.gz"), Some((DArchiveKind::TarGz, "A".into())));
        assert_eq!(k("A.d.tgz"), Some((DArchiveKind::TarGz, "A".into())));
        assert_eq!(k("A.d.gz"), Some((DArchiveKind::TarGz, "A".into())));
        assert_eq!(k("A.d"), None);
        assert_eq!(k("A.mzML.gz"), None);
        assert_eq!(k("A.zip"), None);
        assert_eq!(k(".d.zip"), None);
    }

    #[test]
    fn a_zip_with_the_run_folder_inside_unpacks() {
        let (_t, r) = unpack("run1.d.zip", &zip_bytes("run1.d/"));
        assert_run(&r, "run1");
    }

    #[test]
    fn a_flat_zip_of_the_folder_contents_unpacks() {
        let (_t, r) = unpack("run1.d.zip", &zip_bytes(""));
        assert_run(&r, "run1");
    }

    #[test]
    fn a_run_folder_nested_deeper_is_found_and_takes_the_archive_name() {
        let (_t, r) = unpack("run1.d.zip", &zip_bytes("export/2020/other.d/"));
        assert_run(&r, "run1");
    }

    #[test]
    fn tar_tar_gz_tgz_and_gz_unpack() {
        let (_t, r) = unpack("a.d.tar", &tar_bytes("a.d/"));
        assert_run(&r, "a");
        let (_t, r) = unpack("b.d.tar.gz", &gzip(&tar_bytes("b.d/")));
        assert_run(&r, "b");
        let (_t, r) = unpack("c.d.tgz", &gzip(&tar_bytes("")));
        assert_run(&r, "c");
        let (_t, r) = unpack("d.d.gz", &gzip(&tar_bytes("d.d/d.d/")));
        assert_run(&r, "d");
    }

    #[test]
    fn corrupt_and_foreign_archives_are_errors() {
        let (_t, r) = unpack("bad.d.zip", b"this is not a zip");
        assert!(matches!(r, Err(DArchiveError::Corrupt { .. })), "{r:?}");
        let (_t, r) = unpack("bad.d.tar.gz", b"plain text");
        assert!(matches!(r, Err(DArchiveError::Corrupt { .. })), "{r:?}");
        let truncated = gzip(&tar_bytes("x.d/"));
        let (_t, r) = unpack("bad.d.tgz", &truncated[..truncated.len() / 2]);
        assert!(r.is_err(), "{r:?}");
        let mut w = zip::ZipWriter::new(std::io::Cursor::new(Vec::new()));
        w.start_file("readme.txt", zip::write::SimpleFileOptions::default())
            .unwrap();
        w.write_all(b"hello").unwrap();
        let (_t, r) = unpack("empty.d.zip", &w.finish().unwrap().into_inner());
        assert!(matches!(r, Err(DArchiveError::NoRun { .. })), "{r:?}");
    }

    #[test]
    fn a_symbolic_link_entry_is_refused() {
        let mut builder = tar::Builder::new(Vec::new());
        let mut header = tar::Header::new_gnu();
        header.set_entry_type(tar::EntryType::Symlink);
        header.set_size(0);
        header.set_mode(0o777);
        builder
            .append_link(&mut header, "r.d/analysis.tdf", "/etc/passwd")
            .unwrap();
        let (_t, r) = unpack("link.d.tar", &builder.into_inner().unwrap());
        assert!(matches!(r, Err(DArchiveError::Symlink { .. })), "{r:?}");
    }

    #[test]
    fn a_symbolic_link_zip_entry_is_refused() {
        let mut w = zip::ZipWriter::new(std::io::Cursor::new(Vec::new()));
        let opts = zip::write::SimpleFileOptions::default();
        w.start_file("r.d/analysis.tdf_bin", opts).unwrap();
        w.write_all(b"frames").unwrap();
        w.add_symlink("r.d/analysis.tdf", "/etc/passwd", opts)
            .unwrap();
        let (_t, r) = unpack("link.d.zip", &w.finish().unwrap().into_inner());
        assert!(
            matches!(&r, Err(DArchiveError::Symlink { entry, .. }) if entry == "r.d/analysis.tdf"),
            "{r:?}"
        );
    }

    #[test]
    fn a_zip_entry_outside_the_archive_folder_is_refused() {
        let mut w = zip::ZipWriter::new(std::io::Cursor::new(Vec::new()));
        let opts = zip::write::SimpleFileOptions::default();
        w.start_file("../escaped.txt", opts).unwrap();
        w.write_all(b"x").unwrap();
        let (t, r) = unpack("up.d.zip", &w.finish().unwrap().into_inner());
        assert!(matches!(r, Err(DArchiveError::Corrupt { .. })), "{r:?}");
        assert!(!t.path().join("out").join("escaped.txt").exists());
    }

    #[cfg(unix)]
    #[test]
    fn zip_entry_permissions_are_not_applied() {
        use std::os::unix::fs::PermissionsExt;
        let mut w = zip::ZipWriter::new(std::io::Cursor::new(Vec::new()));
        let opts = zip::write::SimpleFileOptions::default().unix_permissions(0o4777);
        for (name, data) in RUN_FILES {
            w.start_file(format!("s.d/{name}"), opts).unwrap();
            w.write_all(data).unwrap();
        }
        let (_t, r) = unpack("s.d.zip", &w.finish().unwrap().into_inner());
        assert_run(&r, "s");
        let mode = std::fs::metadata(r.unwrap().join("analysis.tdf"))
            .unwrap()
            .permissions()
            .mode();
        assert_eq!(mode & 0o7000, 0, "mode {mode:o}");
        assert_ne!(mode & 0o777, 0o777, "mode {mode:o}");
    }

    #[test]
    fn non_ascii_names_do_not_panic() {
        let k = |n: &str| d_archive_kind(Path::new(n));
        assert_eq!(k("αβγ.d.zip"), Some((DArchiveKind::Zip, "αβγ".into())));
        assert_eq!(
            k("ÉCHαβ.D.TAR.GZ"),
            Some((DArchiveKind::TarGz, "ÉCHαβ".into()))
        );
        assert_eq!(k("échantillon_β.mzML"), None);
        assert_eq!(k("β"), None);
        assert_eq!(k("ααααα.raw"), None);
    }

    #[test]
    fn a_run_folder_nested_eight_levels_is_found() {
        let (_t, r) = unpack("deep.d.zip", &zip_bytes("a/b/c/d/e/f/g/h/"));
        assert_run(&r, "deep");
    }

    #[test]
    fn two_run_folders_are_an_error() {
        let mut bytes = tar::Builder::new(Vec::new());
        for prefix in ["a.d/", "b.d/"] {
            for (name, data) in RUN_FILES {
                let mut header = tar::Header::new_gnu();
                header.set_size(data.len() as u64);
                header.set_mode(0o644);
                header.set_cksum();
                bytes
                    .append_data(&mut header, format!("{prefix}{name}"), data)
                    .unwrap();
            }
        }
        let (_t, r) = unpack("two.d.tar", &bytes.into_inner().unwrap());
        assert!(
            matches!(r, Err(DArchiveError::SeveralRuns { count: 2, .. })),
            "{r:?}"
        );
    }

    #[test]
    fn macos_resource_forks_are_ignored() {
        let mut w = zip::ZipWriter::new(std::io::Cursor::new(Vec::new()));
        let opts = zip::write::SimpleFileOptions::default();
        for prefix in ["r.d/", "__MACOSX/r.d/"] {
            for (name, data) in RUN_FILES {
                w.start_file(format!("{prefix}{name}"), opts).unwrap();
                w.write_all(data).unwrap();
            }
        }
        let (_t, r) = unpack("r.d.zip", &w.finish().unwrap().into_inner());
        assert_run(&r, "r");
    }

    /// Writes `value` at `field` bytes into every header with `signature`.
    fn patch_zip(bytes: &mut [u8], signature: &[u8; 4], field: usize, value: u32) {
        let at: Vec<usize> = bytes
            .windows(4)
            .enumerate()
            .filter(|(_, w)| w == signature)
            .map(|(i, _)| i + field)
            .collect();
        assert!(!at.is_empty());
        for i in at {
            bytes[i..i + 4].copy_from_slice(&value.to_le_bytes());
        }
    }

    const LOCAL_HEADER: &[u8; 4] = b"PK\x03\x04";
    const CENTRAL_HEADER: &[u8; 4] = b"PK\x01\x02";

    #[test]
    fn a_zip_entry_that_inflates_past_its_declared_size_is_refused() {
        let mut w = zip::ZipWriter::new(std::io::Cursor::new(Vec::new()));
        let opts = zip::write::SimpleFileOptions::default()
            .compression_method(zip::CompressionMethod::Deflated);
        for (name, _) in RUN_FILES {
            w.start_file(format!("b.d/{name}"), opts).unwrap();
            w.write_all(&[0u8; 100_000]).unwrap();
        }
        let mut bytes = w.finish().unwrap().into_inner();
        patch_zip(&mut bytes, LOCAL_HEADER, 22, 64);
        patch_zip(&mut bytes, CENTRAL_HEADER, 24, 64);
        let (_t, r) = unpack("b.d.zip", &bytes);
        assert!(matches!(r, Err(DArchiveError::Corrupt { .. })), "{r:?}");
    }

    #[test]
    fn a_zip_whose_entries_claim_more_stored_bytes_than_it_has_is_refused() {
        let mut bytes = zip_bytes("b.d/");
        patch_zip(&mut bytes, LOCAL_HEADER, 18, 1_000_000);
        patch_zip(&mut bytes, CENTRAL_HEADER, 20, 1_000_000);
        let (_t, r) = unpack("b.d.zip", &bytes);
        assert!(matches!(r, Err(DArchiveError::Corrupt { .. })), "{r:?}");
    }

    #[test]
    fn a_sparse_tar_entry_is_refused() {
        let mut builder = tar::Builder::new(Vec::new());
        let mut header = tar::Header::new_gnu();
        header.set_path("s.d/analysis.tdf").unwrap();
        header.set_entry_type(tar::EntryType::GNUSparse);
        header.set_size(0);
        header.set_mode(0o644);
        let gnu = header.as_gnu_mut().unwrap();
        gnu.set_real_size(1 << 20);
        gnu.sparse[0].set_offset(1 << 20);
        gnu.sparse[0].set_length(0);
        header.set_cksum();
        builder.append(&header, std::io::empty()).unwrap();
        let mut header = tar::Header::new_gnu();
        header.set_size(6);
        header.set_mode(0o644);
        header.set_cksum();
        builder
            .append_data(&mut header, "s.d/analysis.tdf_bin", &b"frames"[..])
            .unwrap();
        let (_t, r) = unpack("s.d.tar", &builder.into_inner().unwrap());
        assert!(matches!(r, Err(DArchiveError::Corrupt { .. })), "{r:?}");
    }
}
