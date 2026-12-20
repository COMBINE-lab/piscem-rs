# Changelog

Notable changes to `piscem-rs`. Versions follow [Semantic Versioning](https://semver.org);
pre-1.0, a minor bump may carry breaking changes.

## [0.14.0] — 2026-12-19

### Added

- **Native in-memory `seqproc` batch preprocessing pipeline** (`--features seqproc`, #29):
  `map-scrna` accepts optional `--seqproc-geom <FILE>` and repeatable
  `--seqproc-bind <NAME=PATH>` arguments, streaming synchronized in-memory
  read batches from `seqproc` 0.2.0 directly into mapping threads without
  temporary FASTQ files or FIFOs. Direct geometries without `--seqproc-geom`
  continue to take the unchanged native FASTQ path with zero overhead.
- **Opt-in zero-copy `mmap` index loading** (`--mmap`, #31): `ContigTable` and
  `EqClassMap` can now be mapped directly from disk via `epserde` with
  `MADV_RANDOM`, sharing read-only index pages across concurrent mapping
  processes and cutting index load time. Owned loading remains the default
  for maximum single-process steady-state throughput.
  *Attribution: zero-copy memory-mapped index loading was inspired by
  [VERNIER](https://github.com/openevidence/vernier) (Alexander Tarashansky,
  OpenEvidence).*
- **Streaming CRC32 index artifact checksum manifests** (#30): index builds
  write a CRC32 checksum manifest alongside index artifacts and index loading
  verifies artifact integrity on open.
- **Automated crates.io publishing workflow** (`.github/workflows/publish.yaml`)
  triggered on `piscem-rs-v*` and `seq_geom_parser-v*` tags.

### Changed

- **Breaking API change:** `MapScrnaArgs`, `MapBulkArgs`, and `MapAtacArgs`
  gained `pub mmap: bool` (and `MapScrnaArgs` gained `pub seqproc_geom` and
  `pub seqproc_binds` under `--features seqproc`).
- Enabled `rapidgzip-core/sirocco` inside the `rapidgzip` feature so
  unseeded inflate paths use the pure-Rust `sirocco` backend unified with
  serial gzip decoding.

### Dependencies

- Bump `rapidgzip-core` 0.3.1 → 0.3.2 (1.3x–2.2x faster speculative parallel
  DEFLATE pipeline, lower peak RSS, 16 MiB compressed-payload floor, and
  `sirocco` backend support).
- Bump `sirocco` 0.3.1 → 0.4.2 (unified single copy with `rapidgzip-core`).
- Bump `sshash-lib` and `tiny-dict` 0.8.2 → 0.8.3 (fixes `u32` string-count
  truncation in `encode_sequences_parallel`).
- Bump `paraseq` 0.6.3 → 0.6.5, `sux` 0.15.4 → 0.15.7, `epserde` 0.13.2 →
  0.13.4, and `crc32fast` 1.5.5 → 1.5.6; add optional `seqproc` 0.2.0.

Existing indexes remain readable without rebuilding.

## [0.13.0] — 2026-11-19

### Changed

- **Breaking API change:** `RefInfo::names()` returns
  an `ExactSizeIterator<Item = &str>` instead of `&[String]`. Reference names
  share one string arena with an end offset per name, reducing retained
  metadata memory. Use the iterator directly where callers previously used
  `names().iter()`; `name(i)` still provides indexed access. The index file
  format is unchanged.
- `RefInfo::load_file` reserves name storage from the file size before
  reading, avoiding temporary arena growth and shrinking allocations. Both
  SSHash and Tiny index loaders use it. `RefInfo::load` remains available for
  generic readers, where the total size need not be known.

### Performance

- Strict contig walking compares read/reference blocks every k bases and
  validates only newly entering bases. This avoids rescanning the remaining
  read on every restart, improving long-read walking without changing hit or
  boundary semantics. Default permissive mapping remains effectively unchanged.
- The reference-name arena saves about 10.48 MB of retained metadata memory
  on the reviewed full GENCODE transcriptome. File-backed reservation also
  reduces peak loading memory; no general mapping speedup is claimed.

### Dependencies

- Use published `sshash-lib` and `tiny-dict` 0.8.2, removing the temporary
  SSHash Git override. This includes lazy streaming minimizers, widened bucket
  starts, and the empty-skew-partition correctness fix. The release preserves
  existing index formats.
- Return to upstream `paraseq` 0.6.3, which includes both fixes from
  `paraseq-temp`: truncated FASTQ records are errors, and format errors name
  the offending input. Resizable worker-pool support is retained. Consumers that
  pass paraseq readers or pools through piscem APIs must also switch their
  direct dependency from `paraseq-temp` to `paraseq` 0.6.3 so the types match.
- Require `sux` 0.15.4 and `niffler` 3.0.2. The latter aligns its compression
  dependencies with SSHash's needletail 0.7.4, removing the old zstd 0.13 and
  liblzma 0.3 dependency lines. Refresh compatible patch releases in the lockfile.

Existing indexes remain readable without rebuilding.

## [0.12.4] — 2026-11-17

### Fixed

- **Paired-end fragment lengths were one base too long.** `merge_se_mappings`
  (bulk, scRNA) and `merge_se_mappings_binned` (scATAC) computed the template
  length as `rc.pos + rc_len - fw.pos + 1`. Hit positions are exact 0-based
  leftmost coordinates, so a pair covering `[50, 430)` is 380 bases, not 381.
  The `+1` is inherited from piscem-cpp (`mapping/utils.hpp`, 2022), where it
  came in with the comment "fragment length is (right_pos + right_len -
  left_pos) + 1": the inclusive-end `end - start + 1` applied to an exclusive
  end. Every mapped pair's `frag_len` in bulk and scATAC RAD output (and
  `SimpleHit::frag_len()`, which salmon `--sketch` reads) is now one smaller;
  positions, mapping decisions and orphans are unchanged. With the scATAC Tn5
  shift, a pair's fragment now ends 5 bases before its reverse read's end, as
  in Cell Ranger ATAC `fragments.tsv` (it ended 4 before).
- **scATAC: overlapping mates whose merged fragment mapped to the reverse
  strand were written too far left.** When `map-scatac` merges overlapping
  mates and maps the merged fragment, the record start is
  `min(pos, mate_pos)`, and `mate_pos` was `pos + shorter_len - frag_len - 1`
  for a reverse-strand hit, which lies before the fragment. The fragment's
  start (and end) moved `frag_len - shorter_len + 1` bases left: 3–21 bases
  for 10x 50+49-base reads. Inherited from piscem-cpp `pesc_sc_atac.cpp`. On
  2M PBMC read pairs (chr1+chr2), 34,138 of 371,521 pair records (281,857
  alignments) move.
- **A pair's RAD start is its forward mate's position**
  (`SimpleHit::pair_start`), not `min(pos, mate_pos)`. Mates face each other,
  so the fragment is `[forward mate's 5' end, reverse mate's 5' end)` and
  `frag_len` already measured exactly that; bases a read has past the other
  read's 5' end are adapter read-through. When the reverse mate's projected
  start fell before the forward mate's (dovetailed pairs, or a reverse mate
  reading through past the forward mate's 5' end), the bulk and scATAC writers
  placed the fragment that many bases too far left, and the clip at the
  transcript start shortened it by the same wrong amount. The scATAC overlap
  path now sets `mate_pos` to the longer read's start and `mate_is_fw` to the
  opposite of `is_fw`, so its start is the merged fragment's start as before.
  On map-bulk (-t 1), 342 of 171,770 pair records (sub200k GEUVADIS) and 4,389
  of 474,498 (m500k muscle) move: 2,632 and 83,779 alignments start 1–31 bases
  further right, 9 and 305 of them also get longer (they were clipped at 0
  from the wrong start); FLD means move by under 0.001. On 2M scATAC read
  triplets, 1,288 of 371,521 pair records (2,286 alignments) start 1–19 bases
  further right.
- **scATAC: a mate merge where the shorter read lies inside the longer one
  kept only the shorter read.** `find_overlap` tries the read-through
  (dovetail) merge first and cut the merged fragment to the shorter read. That
  is right when the shorter read runs past the longer read's 5' end (adapter
  read-through), but when the shorter read lies inside the longer one the
  fragment runs on to the longer read's 5' end. The merged fragment is now the
  shorter read followed by the rest of the longer read, so it spans the two
  reads' 5' ends. On 2M 10x PBMC read triplets (R1 50, R3 49 bases), 2,939
  merged pair records change: the 49-base read inside the 50-base one now
  gives a 50-base fragment, not 49 (Tn5-shifted length 41, was 40); 5 of them
  no longer map.

## [0.12.1] — 2026-10-30

### Performance

Mapping output is byte-identical to 0.12.0 (salmon `quant.sf` and RAD files at
`-p 1` and `-p 8`, SRR13638690 / GENCODE v50 and GEUVADIS / Ensembl), and
indexes are unchanged. Together with sshash-lib 0.8.1, salmon `--sketch`
maps ~7–9% faster on x86-64 (1–16 threads) and ~13% faster on Apple M5 at one
thread; selective alignment ~2% faster.

- `ContigTable::contig_entries` reads a contig's span bounds with one
  Elias–Fano select instead of two.
- Packed contig-table entries are decoded straight from the backing words,
  without sux's branch on whether an entry straddles two words (unpredictable
  for 40-bit entries).
- `is_homopolymer` compares eight bytes at a time and tests once, instead of
  an early-exit byte loop that mispredicted on nearly every k-mer.
- **Serial gzip input is decoded with [sirocco](https://crates.io/crates/sirocco)**
  instead of flate2/zlib-rs: ~45% faster decoding on x86-64 and ~40% on
  Apple M5, which matters when a single mapping thread decodes inline.
  Multi-member streams are read in full; non-gzip input still goes through
  niffler; multi-threaded decoding (rapidgzip) is unchanged.

### Dependencies

- sshash-lib 0.8.0 → 0.8.1.
- New: sirocco 0.3 (serial gzip decoding).
- sux is used without its default features (`epserde` and `rayon` only),
  dropping its unused flate2/zstd 0.13 line readers (zstd 0.13 carries the
  RustSec advisories of 2026-10-16).

## [0.12.0] — 2026-10-30

### Breaking

- `MappingCache::hit_map` is now a `HitMap<S>` (new module
  `mapping::hit_map`) instead of a `FixedMap<u32, S>`. It keeps the methods
  callers used (`get`, `get_mut`, `insert`, `iter`, `values`, `len`,
  `is_empty`, `clear`, `&map` iteration) and adds slot access
  (`slot_or_insert`, `slot_mut`). `MappingCache` gains a `run_slots` scratch
  field. `HitMap` iterates in the same order the `FixedMap` did; the order in
  which mappings are *reported* changes for another reason (see Changed).

### Changed

- **Mappings within a record are reported in transcript-id order** (forward
  before reverse when a read maps to a transcript in both orientations),
  instead of hash-map order. The set of mappings and every mapping's content
  are unchanged; paired-end records were already in this order (pairing sorts
  both mates), so only single-end and orphan records change, and only in the
  order of their mappings. Output remains deterministic, and salmon's
  `quant.sf` is unchanged.
- **Index builds are reproducible: contigs are numbered by first appearance
  in the tilings** (reference order, then position; segments in no tiling
  follow by id) instead of by their line in `.cf_seg`. cDBG builders,
  cf1-rs included, write segments in thread-completion order, so two builds
  of the same reference used to give different `.ssi`/`.ctab`/`.ectab`
  files; they are now byte-identical. Contig ids therefore differ from an
  index built by 0.11.x from the same `.cf_seg`. The on-disk format is
  unchanged, so 0.11 indexes still load and need not be rebuilt. Peak RSS of the piscem stage of `build` grows by
  ~0.5 GB (the parsed tilings now overlap the dictionary build).

### Added

- `EqClassMapBuilder::label_hash` and `EqClassMapBuilder::add_sorted_tile`,
  for interning tile labels that were sorted and hashed elsewhere (in
  parallel); EC ids keep their first-occurrence order.

### Performance

- **Index build: `.cf_seq` is parsed once, in parallel**, into packed
  per-reference tile codes (it was read twice, line by line, through a
  SipHash map), and the contig table is filled from those without
  re-parsing. The EC intern table is sized up front instead of growing by
  doubling (each growth rehashed every label), and tile labels are computed,
  sorted and hashed in parallel blocks. GENCODE v50, 16 threads: `.cf_seq`
  passes 4.6 s → 0.6 s, EC table 1.5 s → 0.4 s; the piscem stage of `build`
  8.3 s → 3.2 s.
- **Hit collection tracks only targets still in contention.** A target can be
  accepted only if every valid hit lands on it, so once one is missed it can
  never qualify; `map_read` now keeps just the contenders, ascending by
  transcript id, walking each hit's (ascending) occurrence list against them
  instead of updating a hash map for every occurrence. Accepted mappings are
  the same as before. salmon `--sketch` mapping is ~12% faster on 170 bp reads
  against GENCODE v50 and ~20% on 75 bp reads against Ensembl cDNA.
- **Faster hit collection on multi-isoform references.** Consecutive raw
  hits on one contig share its occurrence list; `collect_mappings_from_hits`
  now resolves that list to accumulator slots once per run and applies the
  run target by target, and `HitMap` answers lookups from a
  generation-stamped direct index instead of hashing. Every accumulator sees
  the same update sequence, and the early stop fires at the same hit.
  Single-threaded mapping on 170 bp reads against GENCODE v50 (48
  occurrences per hit on average) is ~20% faster; short reads on less
  redundant references gain less.
- `SketchHitInfoSimple` drops five fields nothing read (32 bytes, was 52).

## [0.11.1] — 2026-10-22

### Fixed

- **Index files at a dotted prefix are named after the whole prefix.**
  `build -o idx/gencode.v49` wrote its core files with the prefix's last
  dotted component *replaced* (`idx/gencode.ssi`, `.ssi.mphf`, `.ctab`,
  `.refinfo`, `.ectab`, `.tdct`, `.tct`), while `build-poison`, py-piscem
  and the piscem wrapper *appended* (`idx/gencode.v49.poison`,
  `.poison.json`, `.sigs.json`). Two consequences, both silent:
  - a second build at `idx/gencode.v44` overwrote the first one's
    dictionary, so mapping against `idx/gencode.v49` used v44's references
    while `map_info.json` still reported v49's signatures;
  - a decoy table built for a dotted prefix was never loaded (the loader
    looked for `idx/gencode.poison`), so its decoys had no effect.

  Every index file is now `<prefix>.<ext>`, in `build`, `build-poison`,
  `stats`, the loaders and py-piscem. **Decoys built for a dotted-prefix
  index now take effect** wherever poison filtering is enabled, so mapping
  results for such indexes change (reads from decoy sequence are now
  reported as poisoned instead of mapped), exactly as they always did for an
  undotted prefix. Prefixes without a dot in their file name, such as
  simpleaf's `piscem_idx`, are unaffected: same paths, byte-identical files.
- **Indexes built at a dotted prefix by piscem-rs ≤ 0.11.0 still load**,
  with a warning to rebuild. If the core files are absent at the appended
  paths and complete at the old replaced-suffix ones, the whole set is
  loaded from there, never mixed with new-layout files. Signatures come from
  `<prefix>.sigs.json`, where the wrapper wrote them. The poison table and
  its `.poison.json` come from `<prefix>.poison` (written by
  `build-poison -i idx/gencode.v49`) if it exists, else from
  `idx/gencode.poison` (written by `build-poison -i idx/gencode`, and the
  one 0.11.0 read); both were built against the same core files. Such an
  index therefore keeps the decoys 0.11.0 applied and gains the ones built
  at its dotted prefix, which win where both exist; the warning names the
  stem's table when that is the one used. `build-poison` at a dotted prefix
  writes `<prefix>.poison` and leaves the stem's table alone. Because every
  prefix sharing the stem wrote to the old core paths, a second warning
  flags old-layout files whose reference count disagrees with
  `<prefix>.sigs.json`. A rebuild writes the new names and leaves the old
  files in place. An index file given in place of the prefix
  (`-i idx/gencode.ssi`) still loads the index at `idx/gencode`, poison
  table included.
- `-i idx/gencode.ssi` (an index file in place of the prefix) now reads the
  signatures from `idx/gencode.sigs.json`. 0.11.0 looked for
  `idx/gencode.ssi.sigs.json`, so `map_info.json` had no signatures.
- **`build -o dir/` is rejected** before any work, with a message suggesting
  `dir/index`: the prefix must end in a file name (so `dir/.` and `dir/..`
  are rejected too). It used to write `dir.ssi`, ... beside the directory,
  and through the piscem wrapper, which puts its own files inside it, split
  the index in two. Loading is unchanged (`-i dir/` still reads `dir.ssi`,
  ...), but when nothing is there the error now says the prefix ends in a
  separator and names any index inside the directory.
- `build --ram-limit-gib` help: unset does not mean a fixed 8 GiB. It is
  half the memory the process may use (the least of physical RAM,
  `RLIMIT_AS` and the cgroup limit), at least 8 GiB — or all of it when
  less than 8 GiB is usable — and 8 GiB when memory cannot be detected; `0`
  means unlimited.

### Added

- `piscem_rs::index::paths`, so callers such as the piscem wrapper name index
  files the way piscem-rs does instead of concatenating strings:
  `index_artifact_path(prefix, ext)`, `validate_index_prefix(prefix)`,
  `IndexPaths` (finds an index's files on disk in either layout), the
  extension constants, and `BUILD_ARTIFACT_EXTENSIONS` /
  `POISON_ARTIFACT_EXTENSIONS` (the files `build` and `build-poison` own,
  e.g. for `--overwrite` cleanup).

## [0.11.0] — 2026-10-19

### Breaking

- **Index format break (sshash-lib 0.8 / sux 0.15 / PHastR)**: sshash-lib 0.8
  uses sux 0.15's `PHastR` as its MPHF (in place of `ph`'s PHast), and sux
  0.15 moves to epserde 0.13, whose serialized format is incompatible with
  0.12. Indexes must be rebuilt: the sshash `.ssi` fails with its
  format-version error, and the contig table and EC table magics are bumped
  (`PCTAB03` → `PCTAB04`, `PECTB03` → `PECTB04`) since both embed epserde
  `EfSeq`/`BitFieldVec` data. An older contig or EC table now fails with an
  "unsupported ... format, must be rebuilt" error instead of a raw magic
  mismatch. The `.tct` tiny contig table has no epserde data and is
  unchanged. Decoy `.poison` files are now written as `PPOIS02` (see Added),
  which earlier releases cannot read; `PPOIS01` files are still read.
- **RAD output is v2** (see Added): it needs a v2-aware reader, i.e. one
  built on `libradicl` ≥ 0.20. No released alevin-fry can read it yet
  (0.18.3 uses libradicl 0.19), nor piscem-infer 0.6.0; use the alevin-fry
  and piscem-infer releases that follow this one, and keep pipelines
  (simpleaf, bioconda) on piscem 0.10 until those are available.
- Library API: `BuildConfig::single_mphf` is replaced by `mphf_build:
  sshash_lib::MphfBuild` (users of `index::build`). `PoisonTable::keys()`
  yields `CanonicalKmer` by value instead of `&CanonicalKmer`, and
  `PoisonTable::save` writes `PPOIS02`; the previous writer is
  `PoisonTable::save_v1`.

### Added

- `piscem build --mphf streaming|in-memory|partitioned` and
  `--mphf-offline auto|always|never` choose how sshash builds the minimizer
  MPHF (sshash-lib's `MphfBuild`). `streaming` (default) streams the sorted
  minimizers into one function, offline in `--tmp-dir` from 2^24
  minimizers on (`--mphf-offline` overrides); `in-memory` builds one
  function from a copy of the minimizers (no temporary disk); `partitioned`
  builds ~3M-key functions in parallel (no temporary disk, ~25% slower
  minimizer lookups). The index format is the same. `--tmp-dir` now also
  holds the offline MPHF construction records.
- **Self-describing RAD v2 output.** Every mapping mode (scRNA, Flex /
  multi-barcode, scATAC, bulk) now emits the versioned RAD v2 format: an
  8-byte `RAD_FILE` magic, a `major.minor` spec version, a length-prefixed
  prelude extension block, and a semantic **role** suffix on every tag
  descriptor — byte-exact to `libradicl >= 0.20`'s reader. Readers can
  recover the record layout (barcode/UMI widths, collation key, alignment
  fields) from the declared roles rather than by tag-name convention or
  field position. Emitted unconditionally. Roles: scRNA `[Barcode, Umi]`;
  Flex barcodes `Barcode{level}` outer→inner then `Umi`; scATAC barcode +
  `Reference`/`MappingType`/`MappingPosition`/`FragmentLength`; bulk
  `MappingType` + `Orientation`/`MappingPosition`/`FragmentLength`. Validated
  end-to-end (records byte-identical to the legacy header; quantification
  canonically identical) through alevin-fry for scRNA/Flex/scATAC and through
  piscem-infer/salmon for bulk.
- **`.poison` files are written as `PPOIS02`**, a flat format holding the
  in-memory table verbatim: 13% smaller (GRCh38 decoy, 3.76M k-mers:
  106.9 MB → 93.1 MB) and loaded without a rebuild (0.14 s → 0.08 s).
  Earlier releases cannot read it, but this release already requires indexes
  to be rebuilt. `PPOIS01` files are still read; `PoisonTable::save_v1`
  still writes them, byte-identical to earlier releases' files. The table's
  hash seed is stored in the file and chosen per key set: a seed whose layout
  probes more than a random hash's would is skipped at build time, and such a
  layout in a file is re-laid out on load, so no key set can make the table
  slow to build, load or query. See `notes/poison-table-format.md`.

### Performance

- **Poison (decoy) filtering no longer slows mapping.** `scan_raw_hits` used
  to canonicalize every k-mer of every read with hits and probe the poison
  hash map with each one, even though nearly all of them miss. On 10x Flex
  with the 499 `included=FALSE` human probes as decoys (38 poison k-mers;
  simpleaf's `--excluded-probes decoy` default), that took mapping from
  27.9 s to 43.1 s single-threaded (20M reads). Now:
  - a read-side pre-filter keyed by the hit searcher's own forward k-mer
    encoding (both orientations of each poison k-mer) lets the scan roll one
    word per base and probe once per k-mer;
  - for small tables (up to a few thousand poison k-mers) the scan instead
    tests a q-gram every `k - q + 1` bases against a bitmap of the poison
    k-mers' q-grams (~10 tests per 150 bp read instead of 128 probes);
  - only k-mers that pass either filter get the canonical k-mer, the
    position-dependent query and the exact table lookup, so the verdict is
    unchanged;
  - the exact table is a flat open-addressing array with single occurrences
    stored inline (one cache line per lookup instead of four dependent
    accesses), canonicalized from the rolled word.

  Flex decoy overhead: +55% → ~+2% single-threaded; 16-thread wall time
  matches the no-decoy run. scRNA with a GRCh38 decoy (3.3M poison k-mers):
  −10% cycles vs. 0.10, poison load time 0.23 s → 0.11 s, −34 MB peak RSS.
  Output is byte-identical. The filters are built in memory on first use.

### Changed

- `piscem build` is faster and leaner (sshash-lib 0.8): sshash streams the
  minimizers into a single PHastR (offline, in `--tmp-dir`, for large
  references), no longer builds a minimizer → bucket hash map, packs its
  build-time tuples and bucket records tighter, and encodes sequences in
  parallel. Human (cuttlefish human-cr3, 32 threads): 149.6 s → 78.2 s, peak
  RSS 26.7 GB → 7.4 GB (4 threads: 96 s, 7.1 GB). Indexes are byte-identical
  whatever `--threads` they are built with; mapping output and speed are
  unchanged.
- `--single-mphf` is deprecated (hidden; same as `--mphf in-memory`, with a
  warning). It had stopped having any effect once sshash streamed the
  minimizer MPHF.
- Bump `libradicl` (parity-test dev-dependency) 0.18 → 0.21. This does not
  affect emitted bytes — the RAD writer is self-contained and the shipping
  binary does not link libradicl (see #8) — it only exercises the parity
  tests against the current reader.

### Dependencies

- sshash-lib and tiny-dict 0.7.1 → 0.8.0, sux 0.14 → 0.15.2, epserde
  0.12.5 → 0.13.2, value-traits 0.2 → 0.3; `ph-temp` is no longer a
  dependency (see Breaking for the index format).
- **paraseq 0.6.1 replaces 0.5.0**, through `paraseq-temp` 0.6.2-pre.1
  (0.6.1 plus a pool fix; see below) in place of `paraseq-temp` 0.5.0-pre.2.
  The resizable worker pool from noamteyssier/paraseq#78
  first shipped in paraseq 0.5.1 (behind a `pool` feature); since 0.6.0 it is
  always on and is the only implementation behind every parallel entry point.
  Its `ThreadPool` and worker loop are the code paraseq-temp carried, unchanged
  apart from doc comments and the `ProcessError` → `Error` merge, so the thread
  broker drives exactly the same pool; the `Collection` batching (readers per
  batch, share per reader) is the same arithmetic in one consolidated helper.
  No piscem source changes were needed. Other 0.6 changes that reach piscem:
  SIMD record-boundary scanning (faster parsing, identical records), and CRLF
  line endings — a `\r` before `\n` is no longer read as part of the
  sequence. CRLF FASTQ previously mapped the same reads, but each read was one
  base longer, which moved the reported positions of about half the records;
  it now maps exactly like the LF file. For LF input mapping output is
  unchanged: on a synthetic index (scRNA Chromium v3, bulk PE and SE, 200 k
  reads each) RAD files are byte-identical to 0.11.0-dev at 1 and 4 threads
  and record-for-record identical at 16, with equal `map_info.json` counts and
  unmapped-barcode tallies.
- `paraseq-temp` 0.6.2-pre.1 is upstream 0.6.1 plus
  noamteyssier/paraseq#100, published from rob-p/paraseq until a paraseq
  release includes that fix (its library is still named `paraseq`, so
  switching back is a one-line dependency change). 0.6.1's pool checked a worker's index and counted it live as two steps, so a
  shrink landing in between, or a newly woken worker starting beside retirees,
  let one batch per such worker run after the broker had seen the shrink take
  effect: up to a few extra threads for one batch. Output was never affected;
  `paraseq_resize_safety` failed about 1 run in 10; with the fix it passed
  300 of 300 runs.
- paraseq is used with `default-features = false`. Its defaults enable
  `niffler/default`, and from niffler 3.0.1 that links liblzma 0.4, which
  cannot be resolved alongside sshash-lib's needletail (liblzma 0.3).
- `niffler` now uses its default features explicitly. That is the set piscem
  was always built with — paraseq-temp's defaults switched them on through
  feature unification, which made the old `default-features = false` list
  inert — so .xz/.bz2/.zst input keeps working. On its own that list would no
  longer build: niffler 3.0.0's `bz2` feature does not enable a bzip2 backend.
  niffler stays at 3.0.0 while needletail links liblzma 0.3.

## [0.10.0] — 2026-08-30

### Breaking

- **sshash-lib 0.7 / index format break**: sshash-rs 0.7 ports C++ SSHash
  v6.0.0 — one canonical indexing modality (the minimizer is the locus
  minimizing the hash of the *canonical* m-mer, mirror-equivariant at plain
  forward density, with the centre-closest tie-break). Existing `.ssi`
  dictionaries cannot be loaded: `piscem build` indexes must be rebuilt, and
  `Dictionary::load` fails on old files with an explicit rebuild message.
- **`BuildConfig.canonical` removed; `piscem build --canonical` deprecated**:
  the flag chose between modalities that no longer exist. Indexes are always
  canonical and report match orientation; previously-non-canonical indexes
  answered both strands via reverse-complement fallback probing, so mapping
  results are unchanged — lookups now cost a single probe. The CLI flag and
  the py-piscem `canonical=` kwarg are accepted for one release and warn
  (a `DeprecationWarning` in python) when used.

### Changed

- Streaming lookups gain sshash's same-minimizer memos (negative-in-positive
  streams answer from the previous seed's cached locate set): ~33% faster
  streaming on 1%-error reads in sshash's benchmarks, with byte-identical
  per-k-mer results (verified against a 0.6.4 oracle over ~30M lookups and
  against the C++ v6 implementation).
- The sshash `.ssi` header now records the build seed and a hasher guard, so
  a rapidhash behavior change fails loudly at load instead of silently
  corrupting minimizer selection.
- Note on the `.tdct` tiny dictionary: its format is unchanged and
  self-contained, so `--dict tiny` (and `auto`, when a `.tdct` is present)
  loads indexes **across** the `.ssi` format break, in both directions.
  This is sound — the tiny dictionary carries its own copy of the string
  set, and cross-version RAD outputs are bit-identical — but note that
  `--dict sshash` and the tiny path can therefore differ in *which* indexes
  they accept.

## [0.9.2] — 2026-08-10

### Changed

- **`paraseq-temp` 0.5.0-pre.2**: upstream paraseq's released 0.5.0 plus the
  worker pool in its redesigned form (noamteyssier/paraseq#78, superseding
  #75 after upstream review). The pool is now a fixed spawn set with parking:
  the worker count is bounded by construction rather than enforced by
  claim/release accounting — the previous design could stochastically exceed
  its ceiling on small inputs — and a parked worker drops its record buffers,
  so batch memory is proportional to *active* workers. The pool API the
  thread broker drives is unchanged; verified against the full 2.3 B-read
  Flex v2 run (identical mapped count, same converged 42/22 split, wall time
  within the historical band).

## [0.9.1] — 2026-08-09

### Fixed

- **`rapidgzip-core` 0.3.1, closing a lost-wakeup deadlock in the shared decoder
  pool.** The pool's `release` notified waiting decoders without holding the
  scheduler lock, so the final release could slip between a waiter's admission
  check and its park — leaving free decode slots, parked decoders, and no
  future wakeup, with every later admission joining the dead queue. piscem
  itself never reproduced this: its decode cost share keeps enough slots
  granted that admission rarely waits at all. It was found through salmon,
  whose far heavier per-fragment mapping drives the broker to shrink the pool
  to a handful of slots, putting both paired inputs' decoders on the contended
  path where the race window sits. The exposure is nevertheless piscem's too —
  any run whose split leaves the decode side small shares it — so this ships as
  a patch release rather than waiting on the next feature cycle.

## [0.9.0] — 2026-08-09

Supersedes 0.7.0, 0.7.1 and 0.8.0, all of which were **yanked**. Those releases
selected the parallel gzip decoder but never actually decoded in parallel: the
verdict was computed and then had no effect. Mapping output was byte-identical
throughout, so it was a performance failure rather than a correctness one — but it
shipped three times because no test asserted that the decision changed behaviour.
Users on any 0.7.x or 0.8.0 should move to 0.9.0; users on 0.6.4 can upgrade
directly.

### Added

- **Adaptive thread budgeting.** `-t` is now a single execution-slot budget shared
  between mapping and gzip decoding. With `--decoder auto` on seekable gzip input,
  a live thread broker measures each stage's cost while the run proceeds and
  solves for the split rather than guessing it. Measured against swept optima on a
  10x Flex dataset: 5.0% off at `-t 32` and 3.4% off at `-t 64`, settling in 1.4 s
  and 2.6 s. See `docs/threading-and-decompression.md`.
- **Parallel gzip decoding** via a shared decoder pool with one aggregate budget
  across all inputs, replacing per-file thread guesses. On a 150 M read-pair
  dataset this took mapping from 11.28 min to 1.86 min with bit-identical output.
- **`--thread-policy <FILE>`** on all three mapping commands: a JSON document
  overriding thread and decoder policy. Every field is optional; an unknown field
  is an error rather than a silent no-op.
- **`--decoder` for scATAC**, which previously had no way to select a decoder.
- **Machine-readable execution telemetry** in `map_info.json`: the requested and
  effective thread budget, the mapping/decode allocation and how it was chosen,
  the broker's final split and convergence, and consumer cost components.
- **Automatic index-build memory budget.** `build` detects available memory,
  walking the cgroup chain so a container limit is respected rather than the
  host's total.

### Changed

- **`--decoder parallel=N` now honours `-t`.** It previously overwrote the decode
  allocation without reducing the mapping pool, so a pinned request spent both
  sides in full: at `-t 32`, `--decoder parallel=16` ran an average of 41.3
  concurrent threads against a budget of 32. Runs that pin the decoder will now
  use fewer threads than before — correctly — and may take longer as a result.
  `N` remains *per decoder-capable input*; `PISCEM_DECODE_SLOTS=N` sets an
  aggregate and is the better control for reproducible sweeps.
- **The parallel decoder is engaged more conservatively.** It is used only when
  the budget is at least 8 threads per gzip input. Below that the serial decoder
  is faster, because it decodes inline on the mapping threads and so is never
  idle, while a dedicated decode slot cannot map. Measured across 16 cells, the
  serial path won every one where the parallel decoder could not add concurrency,
  by 8–28%. Override with `--thread-policy`.
- **`-t` is capped by available parallelism**, so a cgroup or cpuset limit is
  respected rather than the requested number being taken at face value.
- **Log output defaults to `warn`**, deferring to `RUST_LOG` when it is set.
- The pre-run decoder probe was removed. It predicted the split from a sample and
  landed 7–60% off depending on workload; the broker measures the real run
  instead.

### Fixed

- **RAD output is reproducible.** A run-to-run hash seed made the byte layout of
  equivalent output vary between runs.
- **Non-regular inputs are never handed to the parallel decoder.** A FIFO or
  process substitution (`-r <(zcat …)`) previously risked consuming bytes that
  could not be re-read, and could hang. The downgrade is per file, so a FIFO among
  the inputs no longer costs the regular files their parallel decoder.
- **A failure in the thread broker can no longer fail a run or corrupt its
  output.** A refused resize, an acknowledgement timeout, or a sampler panic
  previously propagated out *after* mapping had completed, unwinding past the RAD
  chunk-count backpatch and leaving a file that parsed cleanly but declared no
  chunks. Broker failures are now advisory, recorded in `map_info.json`.
- Default (non-`rapidgzip`) builds were broken and are restored; both feature
  configurations are covered by CI-equivalent checks.

### Interoperability

- scATAC RAD files name the barcode tag `b`, where C++ piscem used `barcode`;
  reference lengths are written as `u32`, where C++ piscem used `u64`.
  `libradicl` ≥ 0.16 accepts both spellings and the `u32` width, so readers built
  against it — alevin-fry, simpleaf — handle output from either implementation.
  Older readers may not.

### Dependencies

- `rapidgzip-core` 0.3.0, now a released crate rather than a git revision.
- **No git dependencies remain.** `paraseq` was a git revision, which crates.io
  rejects outright, and `thread-broker` was a bare path dependency, which cannot
  be published either. Both are now released crates, which is what makes this
  release publishable at all.
- **`paraseq-temp` 0.5.0-pre.1** replaces the `paraseq` git pin. It is a
  republication of paraseq's unreleased `dev-0.5.0` branch plus the resizable
  worker pool from noamteyssier/paraseq#75, which is what allows the mapping
  thread count to change mid-run. Its library target is still named `paraseq`,
  so nothing about the API changes. **`paraseq` remains the official crate** —
  prefer it once 0.5.0 is released upstream.
- **`thread-broker` 0.1.0**, the control law described above, split out as a
  standalone crate.
- `libradicl` 0.16 → 0.17.
- `sshash-lib` and `tiny-dict` 0.6.3 → 0.6.4, which pins `rapidhash` exactly.
  `sshash-lib` had accepted any 4.x while deriving its minimizer hasher's magic
  constant through `rapidhash::fast::RapidHasher` — documented as unstable
  across versions — and recomputing that constant when an index is *loaded*. A
  future rapidhash release could therefore have made a rebuilt piscem compute
  different minimizers and silently fail to find k-mers in indices built
  earlier. Nothing was broken in practice; the pin closes the window.
- `hashbrown` 0.17 is now a direct dependency, for `HashTable` in
  `index::eq_classes`. It adds no copy to the build tree — it unifies with the
  one `tiny-dict` already resolves.
- `sysinfo` is deliberately held at 0.36: `sux` → `dsi-progress-logger` pins
  `0.36.1`, so bumping only adds a second copy of the crate.
- The `epserde`/`sux`/`value-traits` serialization stack is deliberately held at
  the versions `sshash-lib` requires; they must move together or two copies end up
  either side of the sshash boundary.
- Removed an unused `needletail` entry from the workspace version catalog. The
  version that resolves comes from `sshash-lib` and piscem has no say in it.

## [0.6.4] and earlier

Not tracked in this file. See the commit history.
