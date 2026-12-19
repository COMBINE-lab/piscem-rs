//! End-to-end tests for byte-level index artifact checksums.

use std::path::Path;
use std::process::Command;

use piscem_rs::index::checksums::{IndexChecksums, verify_index_checksums};
use piscem_rs::index::paths::{
    CHECKSUMS_EXT, CTAB_EXT, DICT_EXT, DICT_MPHF_EXT, ECTAB_EXT, POISON_EXT, POISON_JSON_EXT,
    REFINFO_EXT, TCT_EXT, TDCT_EXT, index_artifact_path,
};
use piscem_rs::index::reference_index::ReferenceIndex;
use tempfile::tempdir;

struct Rng(u64);
impl Rng {
    fn next(&mut self) -> u64 {
        self.0 ^= self.0 >> 12;
        self.0 ^= self.0 << 25;
        self.0 ^= self.0 >> 27;
        self.0.wrapping_mul(0x2545_f491_4f6c_dd1d)
    }
    fn seq(&mut self, len: usize) -> Vec<u8> {
        (0..len)
            .map(|_| b"ACGT"[(self.next() % 4) as usize])
            .collect()
    }
}

fn build_test_index_with_tiny_ec_and_poison(dir: &Path) -> std::path::PathBuf {
    let mut rng = Rng(0x5eed_cafe_1234_5678);
    let cfish_prefix = dir.join("cfish");
    let mut seg = String::new();
    let mut seq = String::new();
    let mut refs = Vec::new();
    for i in 0..12usize {
        let s = rng.seq(160);
        seg.push_str(&format!("{i}\t{}\n", String::from_utf8_lossy(&s)));
        seq.push_str(&format!("Reference:{i}_Sequence:tx{i}\t{i}+\n"));
        refs.push(s);
    }
    std::fs::write(index_artifact_path(&cfish_prefix, "cf_seg"), seg).unwrap();
    std::fs::write(index_artifact_path(&cfish_prefix, "cf_seq"), seq).unwrap();
    std::fs::write(index_artifact_path(&cfish_prefix, "json"), "{}").unwrap();

    // Build a decoy FASTA sharing a prefix with tx0 followed by novel sequence
    // so `build-poison` emits real poison k-mers.
    let decoy_path = dir.join("decoy.fa");
    let mut decoy_seq = refs[0][..80].to_vec();
    decoy_seq.extend_from_slice(&rng.seq(80));
    std::fs::write(
        &decoy_path,
        format!(">decoy0\n{}\n", String::from_utf8_lossy(&decoy_seq)),
    )
    .unwrap();

    let idx_prefix = dir.join("idx");
    let bin = env!("CARGO_BIN_EXE_piscem-rs");

    let build_out = Command::new(bin)
        .args([
            "build",
            "-i",
            &cfish_prefix.to_string_lossy(),
            "-o",
            &idx_prefix.to_string_lossy(),
            "-k",
            "31",
            "-m",
            "19",
            "-t",
            "2",
            "--build-ec-table",
            "--dict",
            "tiny",
        ])
        .output()
        .expect("run piscem-rs build");
    assert!(
        build_out.status.success(),
        "build failed:\n{}",
        String::from_utf8_lossy(&build_out.stderr)
    );

    let poison_out = Command::new(bin)
        .args([
            "build-poison",
            "-i",
            &idx_prefix.to_string_lossy(),
            "-d",
            &decoy_path.to_string_lossy(),
            "-t",
            "2",
        ])
        .output()
        .expect("run piscem-rs build-poison");
    assert!(
        poison_out.status.success(),
        "build-poison failed:\n{}",
        String::from_utf8_lossy(&poison_out.stderr)
    );

    idx_prefix
}

#[test]
fn checksums_detect_single_bit_flip_and_truncation_on_every_artifact() {
    let dir = tempdir().unwrap();
    let prefix = build_test_index_with_tiny_ec_and_poison(dir.path());

    let manifest_path = index_artifact_path(&prefix, CHECKSUMS_EXT);
    assert!(
        manifest_path.is_file(),
        "expected checksum manifest to exist"
    );

    let manifest = IndexChecksums::load(&manifest_path).unwrap();
    for ext in [
        DICT_EXT,
        DICT_MPHF_EXT,
        CTAB_EXT,
        REFINFO_EXT,
        ECTAB_EXT,
        TDCT_EXT,
        TCT_EXT,
        POISON_EXT,
        POISON_JSON_EXT,
    ] {
        assert!(
            manifest.files.contains_key(ext),
            "expected manifest to record `{ext}`"
        );
    }

    assert_eq!(verify_index_checksums(&prefix).unwrap(), Some(9));
    ReferenceIndex::load(&prefix, true, true).expect("clean sshash load");
    ReferenceIndex::load_tiny(&prefix, true, true).expect("clean tiny load");

    // 1. Single-bit flip in every sshash-loaded artifact must be caught by `load`.
    for ext in [
        DICT_EXT,
        DICT_MPHF_EXT,
        CTAB_EXT,
        REFINFO_EXT,
        ECTAB_EXT,
        POISON_EXT,
    ] {
        let p = index_artifact_path(&prefix, ext);
        let orig = std::fs::read(&p).unwrap();
        assert!(!orig.is_empty(), "{ext} should be non-empty");
        let mut flipped = orig.clone();
        let mid = flipped.len() / 2;
        flipped[mid] ^= 0x01;
        std::fs::write(&p, &flipped).unwrap();

        let err = ReferenceIndex::load(&prefix, true, true).expect_err(&format!(
            "bit-flip in .{ext} must fail ReferenceIndex::load"
        ));
        let msg = format!("{err:#}");
        assert!(
            msg.contains("integrity check failed") && msg.contains(&p.display().to_string()),
            "unexpected error for .{ext}: {msg}"
        );

        std::fs::write(&p, &orig).unwrap();
    }

    // 2. Single-bit flip in Tiny artifacts must be caught by `load_tiny`.
    for ext in [TDCT_EXT, TCT_EXT] {
        let p = index_artifact_path(&prefix, ext);
        let orig = std::fs::read(&p).unwrap();
        let mut flipped = orig.clone();
        let mid = flipped.len() / 2;
        flipped[mid] ^= 0x80;
        std::fs::write(&p, &flipped).unwrap();

        let err = ReferenceIndex::load_tiny(&prefix, true, true).expect_err(&format!(
            "bit-flip in .{ext} must fail ReferenceIndex::load_tiny"
        ));
        let msg = format!("{err:#}");
        assert!(
            msg.contains("integrity check failed") && msg.contains(&p.display().to_string()),
            "unexpected error for .{ext}: {msg}"
        );

        std::fs::write(&p, &orig).unwrap();
    }

    // 3. Truncation by 1 byte must be rejected immediately.
    for ext in [DICT_EXT, CTAB_EXT, TDCT_EXT] {
        let p = index_artifact_path(&prefix, ext);
        let orig = std::fs::read(&p).unwrap();
        std::fs::write(&p, &orig[..orig.len() - 1]).unwrap();

        let err = if ext == TDCT_EXT {
            ReferenceIndex::load_tiny(&prefix, true, true).unwrap_err()
        } else {
            ReferenceIndex::load(&prefix, true, true).unwrap_err()
        };
        let msg = format!("{err:#}");
        assert!(
            msg.contains("integrity check failed") && msg.contains("bytes"),
            "unexpected truncation error for .{ext}: {msg}"
        );

        std::fs::write(&p, &orig).unwrap();
    }

    // 4. Corrupted manifest JSON must fail load.
    let orig_manifest = std::fs::read(&manifest_path).unwrap();
    std::fs::write(&manifest_path, b"{not valid json").unwrap();
    assert!(ReferenceIndex::load(&prefix, true, true).is_err());
    std::fs::write(&manifest_path, &orig_manifest).unwrap();

    // 5. Backward compatibility: removing `.checksums.json` lets older indexes load cleanly.
    std::fs::remove_file(&manifest_path).unwrap();
    assert_eq!(verify_index_checksums(&prefix).unwrap(), None);
    ReferenceIndex::load(&prefix, true, true).expect("legacy index without manifest loads");
    ReferenceIndex::load_tiny(&prefix, true, true)
        .expect("legacy tiny index without manifest loads");
}

#[cfg(unix)]
#[test]
#[ignore = "real-index timing benchmark (set PISCEM_BENCH_INDEX=/path/to/prefix)"]
fn bench_real_index_checksum_verify() {
    use piscem_rs::index::checksums::hash_file;
    use rayon::prelude::*;
    use std::os::unix::fs::symlink;
    use std::time::Instant;

    let src = std::env::var("PISCEM_BENCH_INDEX")
        .expect("set PISCEM_BENCH_INDEX to an existing piscem index prefix");
    let src_prefix = Path::new(&src);
    let dir = tempdir().unwrap();
    let dst_prefix = dir.path().join("idx");

    let exts = [DICT_EXT, DICT_MPHF_EXT, CTAB_EXT, REFINFO_EXT, ECTAB_EXT];
    let mut present = Vec::new();
    for ext in exts {
        let s = index_artifact_path(src_prefix, ext);
        if s.is_file() {
            symlink(&s, index_artifact_path(&dst_prefix, ext)).unwrap();
            present.push(ext);
        }
    }

    // Generate manifest by parallel hashing (timing hash throughput).
    let t_gen = Instant::now();
    let hashed: Vec<(&str, _)> = present
        .par_iter()
        .map(|&ext| {
            (
                ext,
                hash_file(&index_artifact_path(&dst_prefix, ext)).unwrap(),
            )
        })
        .collect();
    let dt_gen = t_gen.elapsed();
    let mut total_bytes = 0u64;
    let mut manifest = IndexChecksums::new();
    for (ext, cs) in hashed {
        total_bytes += cs.bytes;
        manifest.insert(ext, cs);
    }
    let manifest_path = index_artifact_path(&dst_prefix, CHECKSUMS_EXT);
    manifest.save(&manifest_path).unwrap();

    // Time parallel verification directly.
    let t_ver = Instant::now();
    let n = verify_index_checksums(&dst_prefix).unwrap().unwrap();
    let dt_ver = t_ver.elapsed();

    // Time full ReferenceIndex::load WITH vs WITHOUT checksums (warm page cache).
    let t_load_with = Instant::now();
    let _idx1 = ReferenceIndex::load(&dst_prefix, true, false).unwrap();
    let dt_load_with = t_load_with.elapsed();

    std::fs::remove_file(&manifest_path).unwrap();
    let t_load_without = Instant::now();
    let _idx2 = ReferenceIndex::load(&dst_prefix, true, false).unwrap();
    let dt_load_without = t_load_without.elapsed();

    let gb = total_bytes as f64 / 1e9;
    println!(
        "Human index ({n} artifacts, {gb:.3} GB): gen={:.3}s ({:.1} GB/s) | verify={:.3}s ({:.1} GB/s) | load_without={:.3}s | load_with={:.3}s | overhead={:+.3}s",
        dt_gen.as_secs_f64(),
        gb / dt_gen.as_secs_f64(),
        dt_ver.as_secs_f64(),
        gb / dt_ver.as_secs_f64(),
        dt_load_without.as_secs_f64(),
        dt_load_with.as_secs_f64(),
        dt_load_with.as_secs_f64() - dt_load_without.as_secs_f64(),
    );
}
