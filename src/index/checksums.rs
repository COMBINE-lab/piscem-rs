//! Byte-level integrity checksums for on-disk index artifacts.
//!
//! When an index is saved, every artifact's exact byte length and streaming
//! CRC32 digest are recorded in `<prefix>.checksums.json`. Artifacts serialized
//! directly by `piscem-rs` (`.ctab`, `.refinfo`, `.ectab`, `.tct`, `.poison`,
//! `.poison.json`) are hashed inline while being written via [`HashingWriter`]
//! with zero extra disk I/O; artifacts written by external crates via path
//! (`.ssi`, `.ssi.mphf`, `.tdct`) are hashed in parallel right after saving.
//!
//! On load, if `<prefix>.checksums.json` is present, every artifact being
//! loaded is verified in parallel against its recorded byte length and CRC32
//! digest before parsing, catching silent truncation and bit-flips with an
//! actionable error naming the exact corrupted file. Older indexes without a
//! `.checksums.json` file continue to load without error for full backward
//! compatibility.

use std::collections::BTreeMap;
use std::io::{self, Read, Write};
use std::path::{Path, PathBuf};

use anyhow::{Context, Result, bail};
use rayon::prelude::*;
use serde::{Deserialize, Serialize};

use super::paths::{CHECKSUMS_EXT, IndexPaths, POISON_EXT, POISON_JSON_EXT};

/// Current manifest schema version.
pub const CHECKSUM_FORMAT_VERSION: u32 = 1;
/// Checksum algorithm identifier recorded in the manifest.
pub const CHECKSUM_ALGORITHM: &str = "crc32";

/// Streaming buffer size (256 KiB) for hashing on-disk artifacts.
const HASH_BUF_BYTES: usize = 256 * 1024;

/// Recorded byte length and lowercase hex CRC32 digest of a single index file.
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub struct ArtifactChecksum {
    pub bytes: u64,
    pub hash: String,
}

/// Manifest stored at `<prefix>.checksums.json`.
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub struct IndexChecksums {
    pub format_version: u32,
    pub algorithm: String,
    pub files: BTreeMap<String, ArtifactChecksum>,
}

impl Default for IndexChecksums {
    fn default() -> Self {
        Self::new()
    }
}

impl IndexChecksums {
    /// Create an empty v1 CRC32 manifest.
    pub fn new() -> Self {
        Self {
            format_version: CHECKSUM_FORMAT_VERSION,
            algorithm: CHECKSUM_ALGORITHM.to_string(),
            files: BTreeMap::new(),
        }
    }

    /// Record (or overwrite) the checksum for extension `ext` (e.g. `"ctab"`).
    pub fn insert(&mut self, ext: &str, checksum: ArtifactChecksum) {
        self.files.insert(ext.to_string(), checksum);
    }

    /// Parse and validate a manifest from `path`.
    pub fn load(path: &Path) -> Result<Self> {
        let content = std::fs::read_to_string(path)
            .with_context(|| format!("failed to read checksum manifest {}", path.display()))?;
        let manifest: Self = serde_json::from_str(&content).with_context(|| {
            format!(
                "corrupted or malformed checksum manifest {}",
                path.display()
            )
        })?;
        if manifest.format_version != CHECKSUM_FORMAT_VERSION {
            bail!(
                "unsupported checksum manifest format_version {} in {} (expected {})",
                manifest.format_version,
                path.display(),
                CHECKSUM_FORMAT_VERSION
            );
        }
        if manifest.algorithm != CHECKSUM_ALGORITHM {
            bail!(
                "unsupported checksum algorithm {:?} in {} (expected {:?})",
                manifest.algorithm,
                path.display(),
                CHECKSUM_ALGORITHM
            );
        }
        Ok(manifest)
    }

    /// Write the manifest as pretty-printed JSON to `path`.
    pub fn save(&self, path: &Path) -> Result<()> {
        let json = serde_json::to_string_pretty(self)
            .context("failed to serialize index checksum manifest")?;
        std::fs::write(path, format!("{json}\n"))
            .with_context(|| format!("failed to write checksum manifest {}", path.display()))?;
        Ok(())
    }

    /// Load an existing manifest at `path` (if present), insert/update
    /// `entries`, and write the updated manifest back to `path`.
    pub fn upsert_and_save<'a>(
        path: &Path,
        entries: impl IntoIterator<Item = (&'a str, ArtifactChecksum)>,
    ) -> Result<()> {
        let mut manifest = if path.is_file() {
            Self::load(path)?
        } else {
            Self::new()
        };
        for (ext, checksum) in entries {
            manifest.insert(ext, checksum);
        }
        manifest.save(path)
    }

    /// Verify all extensions in `exts` that have an entry in this manifest,
    /// hashing files in parallel via `rayon`.
    ///
    /// Returns the number of artifacts verified. Fails fast with an error
    /// naming the exact file if any artifact is missing, has the wrong byte
    /// length, or has a CRC32 mismatch.
    pub fn verify_extensions(&self, paths: &IndexPaths, exts: &[&str]) -> Result<usize> {
        let targets: Vec<(PathBuf, &ArtifactChecksum)> = exts
            .iter()
            .filter(|ext| {
                // In the pre-0.11.1 legacy layout, an appended `<prefix>.poison`
                // belongs to `<prefix>`, not to `<stem>.checksums.json`.
                !(matches!(**ext, POISON_EXT | POISON_JSON_EXT)
                    && !paths.poison_shares_core_prefix())
            })
            .filter_map(|ext| {
                self.files
                    .get(*ext)
                    .map(|expected| (paths.file(ext), expected))
            })
            .collect();

        if targets.is_empty() {
            return Ok(0);
        }

        // Fast stat pass first so missing or truncated files fail immediately
        // before streaming gigabytes of data.
        for (path, expected) in &targets {
            let meta = std::fs::metadata(path).with_context(|| {
                format!(
                    "index artifact {} recorded in checksum manifest is missing or unreadable",
                    path.display()
                )
            })?;
            if meta.len() != expected.bytes {
                bail!(
                    "index artifact integrity check failed for {}: expected {} bytes (crc32={}), \
                     found {} bytes; the file may be truncated or corrupted — rebuild or \
                     re-download the index",
                    path.display(),
                    expected.bytes,
                    expected.hash,
                    meta.len(),
                );
            }
        }

        // Stream-hash all verified artifacts in parallel.
        targets.par_iter().try_for_each(|(path, expected)| {
            let got = hash_file(path)?;
            if got.bytes != expected.bytes || got.hash != expected.hash {
                bail!(
                    "index artifact integrity check failed for {}: expected crc32={} ({} bytes), \
                     got crc32={} ({} bytes); the file may be corrupted — rebuild or re-download \
                     the index",
                    path.display(),
                    expected.hash,
                    expected.bytes,
                    got.hash,
                    got.bytes,
                );
            }
            Ok(())
        })?;

        Ok(targets.len())
    }
}

/// A [`Write`] wrapper that computes a streaming CRC32 digest and exact byte
/// count inline while forwarding writes to `inner`.
pub struct HashingWriter<W> {
    inner: W,
    hasher: crc32fast::Hasher,
    bytes: u64,
}

impl<W: Write> HashingWriter<W> {
    pub fn new(inner: W) -> Self {
        Self {
            inner,
            hasher: crc32fast::Hasher::new(),
            bytes: 0,
        }
    }

    /// Flush the inner writer and return the finalized [`ArtifactChecksum`].
    pub fn finish(mut self) -> io::Result<ArtifactChecksum> {
        self.inner.flush()?;
        Ok(ArtifactChecksum {
            bytes: self.bytes,
            hash: format!("{:08x}", self.hasher.finalize()),
        })
    }
}

impl<W: Write> Write for HashingWriter<W> {
    fn write(&mut self, buf: &[u8]) -> io::Result<usize> {
        let n = self.inner.write(buf)?;
        self.hasher.update(&buf[..n]);
        self.bytes += n as u64;
        Ok(n)
    }

    fn flush(&mut self) -> io::Result<()> {
        self.inner.flush()
    }
}

/// Compute the byte length and CRC32 digest of an on-disk file in a single
/// sequential pass.
pub fn hash_file(path: &Path) -> Result<ArtifactChecksum> {
    let mut file = std::fs::File::open(path).with_context(|| {
        format!(
            "failed to open {} for checksum verification",
            path.display()
        )
    })?;
    let mut hasher = crc32fast::Hasher::new();
    let mut buf = vec![0u8; HASH_BUF_BYTES];
    let mut bytes = 0u64;
    loop {
        let n = file.read(&mut buf).with_context(|| {
            format!(
                "failed to read {} for checksum verification",
                path.display()
            )
        })?;
        if n == 0 {
            break;
        }
        hasher.update(&buf[..n]);
        bytes += n as u64;
    }
    Ok(ArtifactChecksum {
        bytes,
        hash: format!("{:08x}", hasher.finalize()),
    })
}

/// Verify all artifacts recorded in `<prefix>.checksums.json`, if present.
///
/// Returns `Ok(None)` when the index has no `.checksums.json` manifest
/// (backward-compatible with older indexes), `Ok(Some(n))` when all `n`
/// recorded artifacts match, or `Err` naming the first corrupted/missing file.
pub fn verify_index_checksums(prefix: &Path) -> Result<Option<usize>> {
    let paths = IndexPaths::resolve(prefix);
    let manifest_path = paths.file(CHECKSUMS_EXT);
    if !manifest_path.is_file() {
        return Ok(None);
    }
    let manifest = IndexChecksums::load(&manifest_path)?;
    let exts: Vec<&str> = manifest.files.keys().map(String::as_str).collect();
    let verified = manifest.verify_extensions(&paths, &exts)?;
    Ok(Some(verified))
}

/// Helper used by `ReferenceIndex::load` and `ReferenceIndex::load_tiny`.
///
/// If `<prefix>.checksums.json` exists, verifies all extensions in `exts` that
/// are recorded in the manifest. If absent, logs at `debug` level and returns
/// `Ok(None)`.
pub(crate) fn verify_loaded_artifacts(paths: &IndexPaths, exts: &[&str]) -> Result<Option<usize>> {
    let manifest_path = paths.file(CHECKSUMS_EXT);
    if !manifest_path.is_file() {
        tracing::debug!(
            "No checksum manifest at {}; skipping artifact integrity check",
            manifest_path.display()
        );
        return Ok(None);
    }
    let manifest = IndexChecksums::load(&manifest_path)?;
    let n = manifest.verify_extensions(paths, exts)?;
    tracing::info!(
        "Verified CRC32 checksums for {} index artifact(s) from {}",
        n,
        manifest_path.display()
    );
    Ok(Some(n))
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::io::Write;
    use tempfile::tempdir;

    #[test]
    fn hashing_writer_matches_hash_file() {
        let dir = tempdir().unwrap();
        let path = dir.path().join("sample.bin");
        let payload: Vec<u8> = (0..1_000_000u32)
            .map(|i| (i.wrapping_mul(31) ^ (i >> 7)) as u8)
            .collect();

        let file = std::fs::File::create(&path).unwrap();
        let mut hw = HashingWriter::new(std::io::BufWriter::new(file));
        for chunk in payload.chunks(4093) {
            hw.write_all(chunk).unwrap();
        }
        let from_writer = hw.finish().unwrap();
        let from_file = hash_file(&path).unwrap();

        assert_eq!(from_writer, from_file);
        assert_eq!(from_writer.bytes, payload.len() as u64);
        assert_eq!(from_writer.hash.len(), 8);
    }

    #[test]
    fn manifest_rejects_bad_version_algorithm_or_json() {
        let dir = tempdir().unwrap();

        let bad_ver = dir.path().join("v2.checksums.json");
        std::fs::write(
            &bad_ver,
            r#"{"format_version":2,"algorithm":"crc32","files":{}}"#,
        )
        .unwrap();
        let err = IndexChecksums::load(&bad_ver).unwrap_err();
        assert!(format!("{err:#}").contains("format_version"));

        let bad_alg = dir.path().join("alg.checksums.json");
        std::fs::write(
            &bad_alg,
            r#"{"format_version":1,"algorithm":"md5","files":{}}"#,
        )
        .unwrap();
        let err = IndexChecksums::load(&bad_alg).unwrap_err();
        assert!(format!("{err:#}").contains("algorithm"));

        let bad_json = dir.path().join("broken.checksums.json");
        std::fs::write(&bad_json, r#"{"format_version":1,"#).unwrap();
        let err = IndexChecksums::load(&bad_json).unwrap_err();
        assert!(format!("{err:#}").contains("corrupted or malformed"));
    }
}
