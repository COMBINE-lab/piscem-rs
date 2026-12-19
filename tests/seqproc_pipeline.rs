//! End-to-end tests for the in-memory `seqproc` batch pipeline in `piscem-rs`.
//!
//! Builds a small synthetic piscem index and paired-end SPLiT-seq-style FASTQ
//! datasets (exact barcodes, 1-mismatch barcodes, 1-mismatch linkers, unmapped
//! cDNA, and rejected fragments) and verifies exact RAD record-level multiset
//! parity and `map_info.json` accounting between:
//!   1. File-backed `seqproc` -> direct `piscem-rs map-scrna` (baseline)
//!   2. In-memory `piscem-rs map-scrna --seqproc-geom ...` across thread counts
//!      (1, 4, 8) and multi-shard `.fastq.gz` inputs.

#![cfg(feature = "seqproc")]

use std::collections::BTreeMap;
use std::fs::File;
use std::io::{BufReader, Read, Write};
use std::path::{Path, PathBuf};

use flate2::Compression;
use flate2::write::GzEncoder;
use libradicl::header::RadPrelude;
use libradicl::rad_types::TagDesc;
use piscem_rs::cli::DictKind;
use piscem_rs::cli::map_scrna::{self, MapScrnaArgs};
use piscem_rs::index::build::BuildConfig;
use piscem_rs::index::paths::index_artifact_path;
use tempfile::TempDir;

const L1: &str = "GTGGCCGATGTTTCGCATCGGCGTACGACT";
const L2: &str = "ATCCACGTGCTTGAGA";

const SPLITSEQ_GEOM: &str = r#"
header { efgdl = 2 }
resources { bc1, bc2, bc3 }

read1 = r:
umi = u[10]
#[search(relative)] #[hamming(2)] l1 = f[GTGGCCGATGTTTCGCATCGGCGTACGACT]
#[search(relative)] #[hamming(1)] l2 = f[ATCCACGTGCTTGAGA]
bc3 = map_with_mismatch(b[8], $bc3, self, 1)
bc2 = map_with_mismatch(b[8], $bc2, self, 1)
bc1 = map_with_mismatch(b[8], $bc1, self, 1)

1{<read1>}
2{<umi><bc3><l1><bc2><l2><bc1>r:}
-> 1{<read1>} 2{<bc1><bc2><bc3><umi>}
"#;

const OUTPUT_GEOMETRY: &str = "1{r:}2{b[24]u[10]}";

struct Rng(u64);

impl Rng {
    fn next(&mut self) -> u64 {
        self.0 ^= self.0 >> 12;
        self.0 ^= self.0 << 25;
        self.0 ^= self.0 >> 27;
        self.0.wrapping_mul(0x2545_f491_4f6c_dd1d)
    }
    fn below(&mut self, n: usize) -> usize {
        (self.next() % n as u64) as usize
    }
    fn seq(&mut self, len: usize) -> Vec<u8> {
        (0..len).map(|_| b"ACGT"[self.below(4)]).collect()
    }
}

fn mutate_one(seq: &[u8], pos: usize) -> Vec<u8> {
    let mut out = seq.to_vec();
    out[pos] = match out[pos] {
        b'A' => b'C',
        b'C' => b'G',
        b'G' => b'T',
        _ => b'A',
    };
    out
}

fn build_synthetic_index(dir: &Path) -> (PathBuf, Vec<Vec<u8>>) {
    let mut rng = Rng(0x5eed_cafe_1234_5678);
    let num_refs = 24;
    let ref_len = 400;
    let refs: Vec<Vec<u8>> = (0..num_refs).map(|_| rng.seq(ref_len)).collect();

    let cfish_prefix = dir.join("tiny_cfish");
    let mut seg = String::new();
    let mut seq = String::new();
    for (i, s) in refs.iter().enumerate() {
        seg += &format!("{i}\t{}\n", std::str::from_utf8(s).unwrap());
        seq += &format!("Reference:{i}_Sequence:txp{i}\t{i}+\n");
    }
    std::fs::write(index_artifact_path(&cfish_prefix, "cf_seg"), seg).unwrap();
    std::fs::write(index_artifact_path(&cfish_prefix, "cf_seq"), seq).unwrap();
    std::fs::write(index_artifact_path(&cfish_prefix, "json"), "{}").unwrap();

    let index_prefix = dir.join("tiny_idx");
    let cfg = BuildConfig {
        input_prefix: cfish_prefix,
        output_prefix: index_prefix.clone(),
        k: 31,
        m: 19,
        build_ec_table: true,
        num_threads: 2,
        seed: 1,
        mphf_build: Default::default(),
        emit_tiny: None,
        tmp_dir: None,
        ram_limit_gib: None,
    };
    piscem_rs::index::build::build_index(&cfg).expect("build tiny index");
    (index_prefix, refs)
}

/// Generate a well-separated list of 8 bp barcodes (minimum Hamming distance >= 3)
/// so 1-mismatch corrections are unambiguous.
fn make_barcodes(seed: u64, count: usize) -> Vec<Vec<u8>> {
    let mut rng = Rng(seed);
    let mut list: Vec<Vec<u8>> = Vec::with_capacity(count);
    while list.len() < count {
        let cand = rng.seq(8);
        if list
            .iter()
            .all(|existing| existing.iter().zip(&cand).filter(|(a, b)| a != b).count() >= 3)
        {
            list.push(cand);
        }
    }
    list
}

fn write_identity_map(path: &Path, barcodes: &[Vec<u8>]) {
    let mut content = String::new();
    for bc in barcodes {
        let s = std::str::from_utf8(bc).unwrap();
        content.push_str(s);
        content.push('\t');
        content.push_str(s);
        content.push('\n');
    }
    std::fs::write(path, content).unwrap();
}

struct SyntheticDataset {
    geom_path: PathBuf,
    bc1_map: PathBuf,
    bc2_map: PathBuf,
    bc3_map: PathBuf,
    r1_plain: PathBuf,
    r2_plain: PathBuf,
    r1_gz_shards: Vec<PathBuf>,
    r2_gz_shards: Vec<PathBuf>,
    total_fragments: u64,
    expected_accepted: u64,
    expected_rejected: u64,
}

fn generate_dataset(
    dir: &Path,
    refs: &[Vec<u8>],
    valid_count: usize,
    invalid_count: usize,
) -> SyntheticDataset {
    let geom_path = dir.join("splitseq.geom");
    std::fs::write(&geom_path, SPLITSEQ_GEOM).unwrap();

    let bc1s = make_barcodes(0x1111, 16);
    let bc2s = make_barcodes(0x2222, 16);
    let bc3s = make_barcodes(0x3333, 16);
    let bc1_map = dir.join("bc1.tsv");
    let bc2_map = dir.join("bc2.tsv");
    let bc3_map = dir.join("bc3.tsv");
    write_identity_map(&bc1_map, &bc1s);
    write_identity_map(&bc2_map, &bc2s);
    write_identity_map(&bc3_map, &bc3s);

    let mut rng = Rng(0x9999_aaaa_bbbb_cccc);
    let mut r1_records: Vec<String> = Vec::with_capacity(valid_count + invalid_count);
    let mut r2_records: Vec<String> = Vec::with_capacity(valid_count + invalid_count);

    for idx in 0..valid_count {
        // 85% mapped cDNA drawn from a transcript, 15% random unmapped cDNA
        let cdna: Vec<u8> = if idx % 20 < 17 {
            let txp = &refs[rng.below(refs.len())];
            let start = rng.below(txp.len() - 75);
            txp[start..start + 75].to_vec()
        } else {
            rng.seq(75)
        };
        let umi = rng.seq(10);
        let mut b1 = bc1s[rng.below(bc1s.len())].clone();
        let mut b2 = bc2s[rng.below(bc2s.len())].clone();
        let mut b3 = bc3s[rng.below(bc3s.len())].clone();
        let mut l1 = L1.as_bytes().to_vec();
        let mut l2 = L2.as_bytes().to_vec();

        // Inject 1-base substitutions into barcodes and linkers on a subset of reads.
        match idx % 5 {
            1 => b1 = mutate_one(&b1, idx % 8),
            2 => b2 = mutate_one(&b2, idx % 8),
            3 => {
                b3 = mutate_one(&b3, idx % 8);
                l1 = mutate_one(&l1, idx % l1.len());
            }
            4 => l2 = mutate_one(&l2, idx % l2.len()),
            _ => {}
        }

        let mut r2_seq = Vec::with_capacity(100);
        r2_seq.extend_from_slice(&umi);
        r2_seq.extend_from_slice(&b3);
        r2_seq.extend_from_slice(&l1);
        r2_seq.extend_from_slice(&b2);
        r2_seq.extend_from_slice(&l2);
        r2_seq.extend_from_slice(&b1);
        r2_seq.extend_from_slice(b"AAAA");

        let q1 = "I".repeat(cdna.len());
        let q2 = "I".repeat(r2_seq.len());
        r1_records.push(format!(
            "@valid_{idx}\n{}\n+\n{q1}\n",
            std::str::from_utf8(&cdna).unwrap()
        ));
        r2_records.push(format!(
            "@valid_{idx}\n{}\n+\n{q2}\n",
            std::str::from_utf8(&r2_seq).unwrap()
        ));
    }

    // Invalid fragments with completely broken linkers -> rejected by seqproc.
    for idx in 0..invalid_count {
        let cdna = &refs[idx % refs.len()][0..75];
        let bad_r2 = "A".repeat(90);
        let q1 = "I".repeat(cdna.len());
        let q2 = "I".repeat(bad_r2.len());
        r1_records.push(format!(
            "@bad_{idx}\n{}\n+\n{q1}\n",
            std::str::from_utf8(cdna).unwrap()
        ));
        r2_records.push(format!("@bad_{idx}\n{bad_r2}\n+\n{q2}\n"));
    }

    let r1_plain = dir.join("raw_R1.fastq");
    let r2_plain = dir.join("raw_R2.fastq");
    std::fs::write(&r1_plain, r1_records.concat()).unwrap();
    std::fs::write(&r2_plain, r2_records.concat()).unwrap();

    // Also split across 2 gzipped shards to exercise multi-shard accelerated gzip input.
    let mid = r1_records.len() / 2;
    let mut r1_gz_shards = Vec::new();
    let mut r2_gz_shards = Vec::new();
    for (shard_idx, (s1, s2)) in [
        (&r1_records[..mid], &r2_records[..mid]),
        (&r1_records[mid..], &r2_records[mid..]),
    ]
    .into_iter()
    .enumerate()
    {
        let p1 = dir.join(format!("shard{shard_idx}_R1.fastq.gz"));
        let p2 = dir.join(format!("shard{shard_idx}_R2.fastq.gz"));
        let mut gz1 = GzEncoder::new(File::create(&p1).unwrap(), Compression::fast());
        gz1.write_all(s1.concat().as_bytes()).unwrap();
        gz1.finish().unwrap();
        let mut gz2 = GzEncoder::new(File::create(&p2).unwrap(), Compression::fast());
        gz2.write_all(s2.concat().as_bytes()).unwrap();
        gz2.finish().unwrap();
        r1_gz_shards.push(p1);
        r2_gz_shards.push(p2);
    }

    SyntheticDataset {
        geom_path,
        bc1_map,
        bc2_map,
        bc3_map,
        r1_plain,
        r2_plain,
        r1_gz_shards,
        r2_gz_shards,
        total_fragments: (valid_count + invalid_count) as u64,
        expected_accepted: valid_count as u64,
        expected_rejected: invalid_count as u64,
    }
}

fn read_tag_int<R: Read>(reader: &mut R, desc: &TagDesc) -> u64 {
    match desc.typeid {
        libradicl::rad_types::RadType::Int(libradicl::rad_types::RadIntId::U8) => {
            let mut b = [0u8; 1];
            reader.read_exact(&mut b).unwrap();
            b[0] as u64
        }
        libradicl::rad_types::RadType::Int(libradicl::rad_types::RadIntId::U16) => {
            let mut b = [0u8; 2];
            reader.read_exact(&mut b).unwrap();
            u16::from_le_bytes(b) as u64
        }
        libradicl::rad_types::RadType::Int(libradicl::rad_types::RadIntId::U32) => {
            let mut b = [0u8; 4];
            reader.read_exact(&mut b).unwrap();
            u32::from_le_bytes(b) as u64
        }
        libradicl::rad_types::RadType::Int(libradicl::rad_types::RadIntId::U64) => {
            let mut b = [0u8; 8];
            reader.read_exact(&mut b).unwrap();
            u64::from_le_bytes(b)
        }
        other => panic!("unexpected RAD tag type: {other:?}"),
    }
}

type ScRecordKey = (u64, u64, Vec<u32>);

/// Parse a single-cell RAD file using `libradicl` and return a frequency map of
/// `(barcode, umi, sorted_compressed_alignments)` records.
fn parse_sc_rad_multiset(path: &Path) -> BTreeMap<ScRecordKey, u64> {
    let mut reader = BufReader::new(File::open(path).unwrap());
    let prelude = RadPrelude::from_bytes(&mut reader).expect("valid RAD prelude");
    assert_eq!(prelude.hdr.is_paired, 0);
    // Skip file-level tag values (bc_len: u16, umi_len: u16)
    let _file_vals = prelude
        .file_tags
        .parse_tags_from_bytes(&mut reader)
        .unwrap();
    assert_eq!(prelude.read_tags.tags.len(), 2);
    let bc_tag = &prelude.read_tags.tags[0];
    let umi_tag = &prelude.read_tags.tags[1];

    let mut counts: BTreeMap<ScRecordKey, u64> = BTreeMap::new();
    let mut b4 = [0u8; 4];
    for _ in 0..prelude.hdr.num_chunks {
        reader.read_exact(&mut b4).unwrap();
        let _chunk_bytes = u32::from_le_bytes(b4);
        reader.read_exact(&mut b4).unwrap();
        let n_recs = u32::from_le_bytes(b4);
        for _ in 0..n_recs {
            reader.read_exact(&mut b4).unwrap();
            let n_alns = u32::from_le_bytes(b4) as usize;
            let bc = read_tag_int(&mut reader, bc_tag);
            let umi = read_tag_int(&mut reader, umi_tag);
            let mut alns = Vec::with_capacity(n_alns);
            for _ in 0..n_alns {
                reader.read_exact(&mut b4).unwrap();
                alns.push(u32::from_le_bytes(b4));
            }
            alns.sort_unstable();
            *counts.entry((bc, umi, alns)).or_insert(0) += 1;
        }
    }
    counts
}

fn parse_unmapped_bc_counts(path: &Path) -> BTreeMap<u64, u64> {
    let bytes = std::fs::read(path).unwrap();
    assert!(bytes.len() >= 3);
    assert_eq!(bytes[0], 1, "unmapped_bc_count version");
    assert_eq!(bytes[1], 1, "single barcode field");
    assert_eq!(bytes[2], 4, "24bp barcode uses u64 (type_id = 4)");
    let body = &bytes[3..];
    assert_eq!(body.len() % 12, 0);
    let mut counts = BTreeMap::new();
    for entry in body.as_chunks::<12>().0 {
        let bc = u64::from_le_bytes(entry[0..8].try_into().unwrap());
        let cnt = u32::from_le_bytes(entry[8..12].try_into().unwrap()) as u64;
        *counts.entry(bc).or_insert(0) += cnt;
    }
    counts
}

fn make_map_args(
    index: &Path,
    read1: Vec<PathBuf>,
    read2: Vec<PathBuf>,
    output: PathBuf,
    threads: usize,
    seqproc_geom: Option<PathBuf>,
    seqproc_binds: Vec<String>,
) -> MapScrnaArgs {
    MapScrnaArgs {
        index: index.to_path_buf(),
        read1,
        read2,
        output,
        threads,
        decoder: "auto".to_string(),
        thread_policy: None,
        geometry: OUTPUT_GEOMETRY.to_string(),
        skipping_strategy: "permissive".to_string(),
        no_poison: true,
        ignore_ambig_hits: false,
        max_ec_card: 4096,
        max_hit_occ: 256,
        max_hit_occ_recover: 1024,
        max_read_occ: 2500,
        with_position: false,
        struct_constraints: false,
        quiet: true,
        dict: DictKind::Sshash,
        mmap: false,
        seqproc_geom,
        seqproc_binds,
    }
}

#[test]
fn seqproc_in_memory_matches_file_backed_rad_across_thread_counts() {
    let tmp = TempDir::new().unwrap();
    let (index_prefix, refs) = build_synthetic_index(tmp.path());
    let ds = generate_dataset(tmp.path(), &refs, 12_000, 1_500);

    // 1. Reference baseline: run file-backed seqproc, then direct piscem map-sc.
    let xform_r1 = tmp.path().join("xform_R1.fastq");
    let xform_r2 = tmp.path().join("xform_R2.fastq");
    {
        let mut bindings = seqproc::resources::ResourceBindings::new();
        bindings.insert("bc1", &ds.bc1_map).unwrap();
        bindings.insert("bc2", &ds.bc2_map).unwrap();
        bindings.insert("bc3", &ds.bc3_map).unwrap();
        let mut cfg = seqproc::execute::RunConfig::new("unused")
            .with_input_lanes([
                seqproc::io_config::InputLane::single(&ds.r1_plain),
                seqproc::io_config::InputLane::single(&ds.r2_plain),
            ])
            .with_outputs([
                seqproc::io_config::OutputTarget::Path(xform_r1.clone()),
                seqproc::io_config::OutputTarget::Path(xform_r2.clone()),
            ]);
        cfg.threads = 2;
        cfg.resource_bindings = bindings;
        cfg.statistics_level = seqproc::execute::StatisticsLevel::Basic;
        let compiled = seqproc::execute::compile_geom_typed(SPLITSEQ_GEOM).unwrap();
        let report = seqproc::execute::run(cfg, compiled).unwrap();
        let stats = report.statistics.unwrap();
        assert_eq!(stats.total_fragments, ds.total_fragments);
        assert_eq!(stats.accepted_fragments, ds.expected_accepted);
        assert_eq!(stats.rejected_fragments, ds.expected_rejected);
    }

    let ref_out = tmp.path().join("out_ref");
    map_scrna::run(make_map_args(
        &index_prefix,
        vec![xform_r1.clone()],
        vec![xform_r2.clone()],
        ref_out.clone(),
        4,
        None,
        vec![],
    ))
    .expect("reference direct map_scrna run");

    let ref_rad = parse_sc_rad_multiset(&ref_out.join("map.rad"));
    let ref_unmapped = parse_unmapped_bc_counts(&ref_out.join("unmapped_bc_count.bin"));
    let ref_info: serde_json::Value =
        serde_json::from_slice(&std::fs::read(ref_out.join("map_info.json")).unwrap()).unwrap();
    let ref_num_reads = ref_info["num_reads"].as_u64().unwrap();
    let ref_num_mapped = ref_info["num_mapped"].as_u64().unwrap();
    assert_eq!(ref_num_reads, ds.expected_accepted);
    if ref_num_mapped <= 9_000 {
        let r1_head: String = std::fs::read_to_string(&xform_r1)
            .unwrap()
            .lines()
            .take(8)
            .collect::<Vec<_>>()
            .join("\n");
        let r2_head: String = std::fs::read_to_string(&xform_r2)
            .unwrap()
            .lines()
            .take(8)
            .collect::<Vec<_>>()
            .join("\n");
        panic!(
            "expected most valid reads to map (got {ref_num_mapped}/{ref_num_reads})\n\
             xform_r1:\n{r1_head}\nxform_r2:\n{r2_head}\nref_info={ref_info}"
        );
    }
    assert!(!ref_unmapped.is_empty(), "expected unmapped barcodes");
    assert!(ref_info.get("seqproc").is_none());

    let binds = vec![
        format!("bc1={}", ds.bc1_map.display()),
        format!("bc2={}", ds.bc2_map.display()),
        format!("bc3={}", ds.bc3_map.display()),
    ];

    // 2. Compare in-memory seqproc pipeline across thread counts and multi-shard gzip inputs.
    let cases: Vec<(&str, Vec<PathBuf>, Vec<PathBuf>, usize)> = vec![
        (
            "plain_t1",
            vec![ds.r1_plain.clone()],
            vec![ds.r2_plain.clone()],
            1,
        ),
        (
            "plain_t4",
            vec![ds.r1_plain.clone()],
            vec![ds.r2_plain.clone()],
            4,
        ),
        (
            "plain_t8",
            vec![ds.r1_plain.clone()],
            vec![ds.r2_plain.clone()],
            8,
        ),
        (
            "gz_shards_t8",
            ds.r1_gz_shards.clone(),
            ds.r2_gz_shards.clone(),
            8,
        ),
    ];

    for (label, r1s, r2s, threads) in cases {
        let out_dir = tmp.path().join(format!("out_{label}"));
        map_scrna::run(make_map_args(
            &index_prefix,
            r1s,
            r2s,
            out_dir.clone(),
            threads,
            Some(ds.geom_path.clone()),
            binds.clone(),
        ))
        .unwrap_or_else(|e| panic!("in-memory seqproc run failed for {label}: {e:#}"));

        let rad = parse_sc_rad_multiset(&out_dir.join("map.rad"));
        assert_eq!(rad, ref_rad, "RAD record multiset mismatch for {label}");

        let unmapped = parse_unmapped_bc_counts(&out_dir.join("unmapped_bc_count.bin"));
        assert_eq!(
            unmapped, ref_unmapped,
            "unmapped barcode counts mismatch for {label}"
        );

        let info: serde_json::Value =
            serde_json::from_slice(&std::fs::read(out_dir.join("map_info.json")).unwrap()).unwrap();
        assert_eq!(info["num_reads"].as_u64(), Some(ref_num_reads), "{label}");
        assert_eq!(info["num_mapped"].as_u64(), Some(ref_num_mapped), "{label}");
        assert_eq!(
            info["seqproc"]["total_fragments"].as_u64(),
            Some(ds.total_fragments),
            "{label}"
        );
        assert_eq!(
            info["seqproc"]["accepted_fragments"].as_u64(),
            Some(ds.expected_accepted),
            "{label}"
        );
        assert_eq!(
            info["seqproc"]["rejected_fragments"].as_u64(),
            Some(ds.expected_rejected),
            "{label}"
        );
        assert_eq!(
            info["seqproc"]["failed_parsing"].as_u64(),
            Some(0),
            "{label}"
        );
    }
}

#[test]
fn seqproc_cli_validation_fails_fast_before_index_load() {
    let tmp = TempDir::new().unwrap();
    let fake_index = tmp.path().join("nonexistent_index");
    let dummy_r1 = tmp.path().join("r1.fq");
    let dummy_r2 = tmp.path().join("r2.fq");

    // 1. --seqproc-bind without --seqproc-geom
    let err = map_scrna::run(make_map_args(
        &fake_index,
        vec![dummy_r1.clone()],
        vec![dummy_r2.clone()],
        tmp.path().join("out1"),
        2,
        None,
        vec!["bc1=/tmp/foo.tsv".to_string()],
    ))
    .unwrap_err();
    assert!(
        err.to_string()
            .contains("--seqproc-bind requires --seqproc-geom"),
        "unexpected error: {err:#}"
    );

    // 2. Single-lane output geometry rejected before loading index
    let one_lane = tmp.path().join("one_lane.geom");
    std::fs::write(
        &one_lane,
        "header { efgdl = 2 }\n1{b<bc>[8]r:}2{r:} -> 1{<bc>}\n",
    )
    .unwrap();
    let err = map_scrna::run(make_map_args(
        &fake_index,
        vec![dummy_r1.clone()],
        vec![dummy_r2.clone()],
        tmp.path().join("out2"),
        2,
        Some(one_lane),
        vec![],
    ))
    .unwrap_err();
    assert!(
        err.to_string().contains("emits 1 output lanes"),
        "unexpected error: {err:#}"
    );
}
