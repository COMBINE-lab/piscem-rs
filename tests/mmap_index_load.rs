//! Tests and real-index benchmarks for zero-copy `epserde` mmap loading of
//! `ContigTable` (`.ctab`) and `EqClassMap` (`.ectab`).

use std::io::BufReader;
use std::path::Path;

use piscem_rs::index::contig_table::{ContigTable, ContigTableBuilder};
use piscem_rs::index::eq_classes::{EqClassMap, EqClassMapBuilder, Orientation};
use tempfile::tempdir;

#[test]
fn contig_table_mmap_matches_owned_and_roundtrips() {
    let mut builder = ContigTableBuilder::new(200, 100_000, 50_000);
    for c in 0..200u64 {
        let n_occ = (c % 7) as usize;
        for j in 0..n_occ {
            let ref_id = ((c * 13 + j as u64 * 7) % 50_000) as u32;
            let pos = ((c * 97 + j as u64 * 31) % 100_000) as u32;
            let is_fw = (c + j as u64).is_multiple_of(2);
            builder.add_occurrence(c as u32, ref_id, pos, is_fw);
        }
    }
    let owned = builder.build();
    assert!(!owned.is_mmap());

    let dir = tempdir().unwrap();
    let path = dir.path().join("test.ctab");
    let mut f = std::fs::File::create(&path).unwrap();
    owned.save(&mut f).unwrap();
    drop(f);

    let mapped = ContigTable::load_file(&path).unwrap();
    assert!(
        mapped.is_mmap(),
        "expected ContigTable::load_file to engage zero-copy mmap"
    );
    assert_eq!(mapped.num_contigs(), owned.num_contigs());
    assert_eq!(mapped.num_entries(), owned.num_entries());
    assert_eq!(mapped.ref_len_bits(), owned.ref_len_bits());
    assert_eq!(mapped.num_ref_bits(), owned.num_ref_bits());

    for c in 0..owned.num_contigs() as u64 {
        let s_own = owned.contig_entries(c);
        let s_map = mapped.contig_entries(c);
        assert_eq!(s_own.len(), s_map.len());
        let v_own: Vec<u64> = s_own.iter().collect();
        let v_map: Vec<u64> = s_map.iter().collect();
        assert_eq!(v_own, v_map);
        for (i, &expected) in v_own.iter().enumerate() {
            assert_eq!(s_map.get(i), expected);
        }
    }

    // Re-saving an mmap'd ContigTable must produce byte-identical output.
    let mut raw_own = Vec::new();
    let mut raw_map = Vec::new();
    owned.save(&mut raw_own).unwrap();
    mapped.save(&mut raw_map).unwrap();
    assert_eq!(raw_own, raw_map);
}

#[test]
fn eq_class_map_mmap_matches_owned_and_roundtrips() {
    let mut builder = EqClassMapBuilder::new(150);
    for t in 0..150u64 {
        let n = 1 + (t % 5) as usize;
        let mut labels = Vec::with_capacity(n);
        for j in 0..n {
            let tid = ((t * 7 + j as u64 * 11) % 40) as u32;
            let ori = match (t + j as u64) % 3 {
                0 => Orientation::Forward,
                1 => Orientation::ReverseComplement,
                _ => Orientation::Both,
            };
            labels.push((tid, ori));
        }
        builder.add_tile(t as usize, labels);
    }
    let owned = builder.build();
    assert!(!owned.is_mmap());

    let dir = tempdir().unwrap();
    let path = dir.path().join("test.ectab");
    let mut f = std::fs::File::create(&path).unwrap();
    owned.save(&mut f).unwrap();
    drop(f);

    let mapped = EqClassMap::load_file(&path).unwrap();
    assert!(
        mapped.is_mmap(),
        "expected EqClassMap::load_file to engage zero-copy mmap"
    );
    assert_eq!(mapped.num_tiles(), owned.num_tiles());
    assert_eq!(mapped.num_ecs(), owned.num_ecs());
    assert_eq!(mapped.num_label_entries(), owned.num_label_entries());

    for t in 0..owned.num_tiles() as u64 {
        assert_eq!(mapped.ec_for_tile(t), owned.ec_for_tile(t));
        let s_own = owned.entries_for_tile(t);
        let s_map = mapped.entries_for_tile(t);
        let v_own: Vec<u64> = s_own.iter().collect();
        let v_map: Vec<u64> = s_map.iter().collect();
        assert_eq!(v_own, v_map);
        for (i, &expected) in v_own.iter().enumerate() {
            assert_eq!(s_map.get(i), expected);
        }
    }

    let mut raw_own = Vec::new();
    let mut raw_map = Vec::new();
    owned.save(&mut raw_own).unwrap();
    mapped.save(&mut raw_map).unwrap();
    assert_eq!(raw_own, raw_map);
}

#[test]
#[ignore = "real human splici index benchmark (set PISCEM_BENCH_INDEX=/path/to/prefix)"]
fn bench_real_index_mmap_vs_owned() {
    use std::time::Instant;

    let src = std::env::var("PISCEM_BENCH_INDEX")
        .expect("set PISCEM_BENCH_INDEX to an existing piscem index prefix");
    let ctab_path = Path::new(&src).with_added_extension("ctab");
    let ectab_path = Path::new(&src).with_added_extension("ectab");

    let t0 = Instant::now();
    let ctab_owned = ContigTable::load(&mut BufReader::new(
        std::fs::File::open(&ctab_path).unwrap(),
    ))
    .unwrap();
    let dt_ctab_owned = t0.elapsed();

    let t1 = Instant::now();
    let ctab_mmap = ContigTable::load_file(&ctab_path).unwrap();
    let dt_ctab_mmap = t1.elapsed();
    assert!(
        ctab_mmap.is_mmap(),
        "real .ctab must load via zero-copy mmap"
    );

    // Spot-check 10,000 evenly spaced contigs for exact parity.
    let step = (ctab_owned.num_contigs() / 10_000).max(1);
    for c in (0..ctab_owned.num_contigs()).step_by(step) {
        let a: Vec<u64> = ctab_owned.contig_entries(c as u64).iter().collect();
        let b: Vec<u64> = ctab_mmap.contig_entries(c as u64).iter().collect();
        assert_eq!(a, b, "contig {c} mismatch");
    }

    let t2 = Instant::now();
    let ec_owned = EqClassMap::load(&mut BufReader::new(
        std::fs::File::open(&ectab_path).unwrap(),
    ))
    .unwrap();
    let dt_ec_owned = t2.elapsed();

    let t3 = Instant::now();
    let ec_mmap = EqClassMap::load_file(&ectab_path).unwrap();
    let dt_ec_mmap = t3.elapsed();
    assert!(
        ec_mmap.is_mmap(),
        "real .ectab must load via zero-copy mmap"
    );

    let ec_step = (ec_owned.num_tiles() / 10_000).max(1);
    for t in (0..ec_owned.num_tiles()).step_by(ec_step) {
        assert_eq!(
            ec_owned.ec_for_tile(t as u64),
            ec_mmap.ec_for_tile(t as u64)
        );
        let a: Vec<u64> = ec_owned.entries_for_tile(t as u64).iter().collect();
        let b: Vec<u64> = ec_mmap.entries_for_tile(t as u64).iter().collect();
        assert_eq!(a, b, "tile {t} EC mismatch");
    }

    println!(
        "ctab ({:.2} GB): owned={:.1}ms vs mmap={:.3}ms ({:.0}x faster, is_mmap={})",
        ctab_owned.size_bytes() as f64 / 1e9,
        dt_ctab_owned.as_secs_f64() * 1e3,
        dt_ctab_mmap.as_secs_f64() * 1e3,
        dt_ctab_owned.as_secs_f64() / dt_ctab_mmap.as_secs_f64(),
        ctab_mmap.is_mmap(),
    );
    println!(
        "ectab ({:.2} GB): owned={:.1}ms vs mmap={:.3}ms ({:.0}x faster, is_mmap={})",
        ec_owned.size_bytes() as f64 / 1e9,
        dt_ec_owned.as_secs_f64() * 1e3,
        dt_ec_mmap.as_secs_f64() * 1e3,
        dt_ec_owned.as_secs_f64() / dt_ec_mmap.as_secs_f64(),
        ec_mmap.is_mmap(),
    );
}
