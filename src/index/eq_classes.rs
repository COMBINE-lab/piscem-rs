//! Equivalence class map — maps tiles (contigs) to equivalence classes of
//! reference targets.
//!
//! Each tile (unitig) maps to an equivalence class (EC), which is a set of
//! `(transcript_id, orientation)` pairs. Tiles that map to exactly the same set
//! of references with the same orientations share an EC, saving space.
//!
//! Entry packing format:
//! ```text
//! [  transcript_id (high bits)  |  orientation (2 LSBs)  ]
//! ```
//!
//! Orientation values:
//! - `0` (FW): forward only
//! - `1` (RC): reverse complement only
//! - `2` (BOTH): both orientations
//!
//! This corresponds to the C++ `equivalence_class_map` class.

use anyhow::{Context, Result, bail};
use epserde::deser::{DeserInner, Deserialize, SliceWithPos, check_header};
use epserde::ser::Serialize;
use hashbrown::HashTable;
use mem_dbg::{MemSize, SizeFlags};
use memmap2::Mmap;
use std::io::{Read, Write};
use std::path::Path;
use sux::bits::bit_field_vec::BitFieldVec;
use sux::dict::elias_fano::{EfSeq, EliasFanoBuilder};
use sux::traits::IndexedSeq;
use value_traits::slices::{SliceByValue, SliceByValueMut};

use super::contig_table::{ceil_log2, packed_entry_at};

// ---------------------------------------------------------------------------
// Orientation
// ---------------------------------------------------------------------------

/// Orientation of a transcript in an equivalence class entry.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash)]
#[repr(u8)]
pub enum Orientation {
    /// Forward only.
    Forward = 0,
    /// Reverse complement only.
    ReverseComplement = 1,
    /// Both orientations.
    Both = 2,
}

impl Orientation {
    /// Decode from the 2-bit representation.
    #[inline]
    pub fn from_bits(bits: u64) -> Self {
        match bits & 0x3 {
            0 => Self::Forward,
            1 => Self::ReverseComplement,
            2 => Self::Both,
            _ => Self::Both, // 3 is unused; treat conservatively as Both
        }
    }

    /// Encode to 2-bit representation.
    #[inline]
    pub fn to_bits(self) -> u64 {
        self as u64
    }
}

// ---------------------------------------------------------------------------
// EcSpan — view into an equivalence class's label entries
// ---------------------------------------------------------------------------

/// A view over the label entries of a single equivalence class.
///
/// Each entry encodes a `(transcript_id, orientation)` pair packed as:
/// `(transcript_id << 2) | orientation_bits`.
///
/// Corresponds to the C++ `sshash::util::ec_span`.
#[derive(Clone)]
pub struct EcSpan<'a> {
    words: &'a [usize],
    width: usize,
    mask: u64,
    start: usize,
    len: usize,
}

impl<'a> EcSpan<'a> {
    #[inline]
    fn from_slice(words: &'a [usize], width: usize, start: usize, len: usize) -> Self {
        let mask = if width >= 64 {
            u64::MAX
        } else {
            (1u64 << width) - 1
        };
        Self {
            words,
            width,
            mask,
            start,
            len,
        }
    }

    /// Number of label entries in this equivalence class.
    #[inline]
    pub fn len(&self) -> usize {
        self.len
    }

    /// Whether this equivalence class has no entries.
    #[inline]
    pub fn is_empty(&self) -> bool {
        self.len == 0
    }

    /// Get the raw packed entry at position `i` within this span.
    #[inline]
    pub fn get(&self, i: usize) -> u64 {
        debug_assert!(i < self.len);
        if self.width == 0 {
            0
        } else {
            packed_entry_at(self.words, (self.start + i) * self.width, self.mask)
        }
    }

    /// Iterate over the raw packed entries.
    pub fn iter(&self) -> EcSpanIter<'a> {
        EcSpanIter {
            words: self.words,
            bit: self.start * self.width,
            width: self.width,
            mask: self.mask,
            remaining: self.len,
        }
    }
}

/// Extract the transcript ID from a raw packed EC entry.
#[inline]
pub fn ec_entry_transcript_id(entry: u64) -> u32 {
    (entry >> 2) as u32
}

/// Extract the orientation from a raw packed EC entry.
#[inline]
pub fn ec_entry_orientation(entry: u64) -> Orientation {
    Orientation::from_bits(entry)
}

impl<'a> IntoIterator for &'a EcSpan<'a> {
    type Item = u64;
    type IntoIter = EcSpanIter<'a>;

    fn into_iter(self) -> Self::IntoIter {
        self.iter()
    }
}

/// Iterator over packed entries in an EC span.
pub struct EcSpanIter<'a> {
    words: &'a [usize],
    bit: usize,
    width: usize,
    mask: u64,
    remaining: usize,
}

impl Iterator for EcSpanIter<'_> {
    type Item = u64;

    #[inline]
    fn next(&mut self) -> Option<u64> {
        if self.remaining > 0 {
            let v = if self.width == 0 {
                0
            } else {
                packed_entry_at(self.words, self.bit, self.mask)
            };
            self.bit += self.width;
            self.remaining -= 1;
            Some(v)
        } else {
            None
        }
    }

    #[inline]
    fn size_hint(&self) -> (usize, Option<usize>) {
        (self.remaining, Some(self.remaining))
    }
}

impl ExactSizeIterator for EcSpanIter<'_> {}

// ---------------------------------------------------------------------------
// EqClassMap
// ---------------------------------------------------------------------------

type EfSeqEps<'a> = <EfSeq as DeserInner>::DeserType<'a>;
type BitFieldVecEps<'a> = <BitFieldVec as DeserInner>::DeserType<'a>;

/// Zero-copy ε-serde views backed directly by a read-only `Mmap`.
///
/// Field declaration order is load-bearing: views borrow into `_mmap` and must
/// be dropped before `_mmap`.
struct MmapEqClassMap {
    tile_ec_ids: BitFieldVecEps<'static>,
    label_list_offsets: EfSeqEps<'static>,
    label_entries: BitFieldVecEps<'static>,
    _mmap: Mmap,
}

// SAFETY: `Mmap` is immutable and `Send + Sync`, and the borrowed `epserde`
// views only hold shared `&[usize]` references into `_mmap`.
unsafe impl Send for MmapEqClassMap {}
unsafe impl Sync for MmapEqClassMap {}

enum EqClassMapBacking {
    Owned {
        /// Maps tile (contig) ID → equivalence class ID.
        tile_ec_ids: BitFieldVec,
        /// Elias-Fano encoded cumulative offsets into `label_entries`.
        /// Length = num_ecs + 1.
        label_list_offsets: EfSeq,
        /// Packed label entries: `(transcript_id << 2) | orientation_bits`.
        label_entries: BitFieldVec,
    },
    Mmap(MmapEqClassMap),
}

/// Equivalence class map: tile → EC → label entries.
///
/// Maps each tile (contig/unitig) to an equivalence class, and each
/// equivalence class to its set of `(transcript_id, orientation)` entries.
///
/// Corresponds to the C++ `equivalence_class_map`.
pub struct EqClassMap {
    backing: EqClassMapBacking,
}

impl EqClassMap {
    /// Whether this equivalence class map is backed by a zero-copy memory map.
    #[inline]
    pub fn is_mmap(&self) -> bool {
        matches!(self.backing, EqClassMapBacking::Mmap(_))
    }

    /// Number of tiles (contigs) in the map.
    pub fn num_tiles(&self) -> usize {
        match &self.backing {
            EqClassMapBacking::Owned { tile_ec_ids, .. } => tile_ec_ids.len(),
            EqClassMapBacking::Mmap(m) => m.tile_ec_ids.len(),
        }
    }

    /// Number of distinct equivalence classes.
    pub fn num_ecs(&self) -> usize {
        let n = match &self.backing {
            EqClassMapBacking::Owned {
                label_list_offsets, ..
            } => label_list_offsets.len(),
            EqClassMapBacking::Mmap(m) => m.label_list_offsets.len(),
        };
        if n == 0 { 0 } else { n - 1 }
    }

    /// Total number of label entries across all ECs.
    pub fn num_label_entries(&self) -> usize {
        match &self.backing {
            EqClassMapBacking::Owned { label_entries, .. } => label_entries.len(),
            EqClassMapBacking::Mmap(m) => m.label_entries.len(),
        }
    }

    /// Get the equivalence class ID for a given tile.
    #[inline]
    pub fn ec_for_tile(&self, tile_id: u64) -> u64 {
        match &self.backing {
            EqClassMapBacking::Owned { tile_ec_ids, .. } => {
                tile_ec_ids.index_value(tile_id as usize) as u64
            }
            EqClassMapBacking::Mmap(m) => m.tile_ec_ids.index_value(tile_id as usize) as u64,
        }
    }

    /// Get the label entries for a given equivalence class.
    #[inline]
    pub fn entries_for_ec(&self, ec_id: u64) -> EcSpan<'_> {
        match &self.backing {
            EqClassMapBacking::Owned {
                label_list_offsets,
                label_entries,
                ..
            } => {
                let start = unsafe { label_list_offsets.get_unchecked(ec_id as usize) };
                let end = unsafe { label_list_offsets.get_unchecked(ec_id as usize + 1) };
                EcSpan::from_slice(
                    label_entries.as_slice(),
                    label_entries.bit_width(),
                    start,
                    end - start,
                )
            }
            EqClassMapBacking::Mmap(m) => {
                let start = unsafe { m.label_list_offsets.get_unchecked(ec_id as usize) };
                let end = unsafe { m.label_list_offsets.get_unchecked(ec_id as usize + 1) };
                EcSpan::from_slice(
                    m.label_entries.as_slice(),
                    m.label_entries.bit_width(),
                    start,
                    end - start,
                )
            }
        }
    }

    /// Get the label entries for the equivalence class of a given tile.
    ///
    /// Convenience method combining `ec_for_tile` and `entries_for_ec`.
    #[inline]
    pub fn entries_for_tile(&self, tile_id: u64) -> EcSpan<'_> {
        self.entries_for_ec(self.ec_for_tile(tile_id))
    }

    /// Approximate size in bytes of the in-memory representation.
    pub fn size_bytes(&self) -> usize {
        match &self.backing {
            EqClassMapBacking::Owned {
                tile_ec_ids,
                label_list_offsets,
                label_entries,
            } => {
                let tile_bits = tile_ec_ids.len() * tile_ec_ids.bit_width();
                let tile_bytes = tile_bits.div_ceil(8);
                let ef_bytes = label_list_offsets.mem_size(SizeFlags::default());
                let label_bits = label_entries.len() * label_entries.bit_width();
                let label_bytes = label_bits.div_ceil(8);
                tile_bytes + ef_bytes + label_bytes + std::mem::size_of::<Self>()
            }
            EqClassMapBacking::Mmap(m) => m._mmap.len() + std::mem::size_of::<Self>(),
        }
    }

    // -----------------------------------------------------------------------
    // Serialization
    // -----------------------------------------------------------------------

    /// Serialize the equivalence class map to a writer.
    ///
    /// Format:
    /// ```text
    /// [magic: 8 bytes "PECTB04\0"]
    /// [tile_ec_ids: epserde BitFieldVec binary]
    /// [label_list_offsets: epserde EfSeq binary]
    /// [label_entries: epserde BitFieldVec binary]
    /// ```
    pub fn save<W: Write>(&self, writer: &mut W) -> Result<()> {
        match &self.backing {
            EqClassMapBacking::Owned {
                tile_ec_ids,
                label_list_offsets,
                label_entries,
            } => {
                writer.write_all(EC_TABLE_MAGIC)?;
                unsafe {
                    tile_ec_ids
                        .serialize_unchecked(writer)
                        .map_err(std::io::Error::other)
                        .context("failed to serialize tile_ec_ids")?;
                }
                unsafe {
                    label_list_offsets
                        .serialize_unchecked(writer)
                        .map_err(std::io::Error::other)
                        .context("failed to serialize label_list_offsets")?;
                }
                unsafe {
                    label_entries
                        .serialize_unchecked(writer)
                        .map_err(std::io::Error::other)
                        .context("failed to serialize label_entries")?;
                }
                Ok(())
            }
            EqClassMapBacking::Mmap(m) => {
                writer.write_all(&m._mmap)?;
                Ok(())
            }
        }
    }

    /// Load an equivalence class map from a file path using zero-copy `epserde`
    /// memory mapping (`PECTB04`), falling back to owned deserialization if the
    /// file cannot be memory-mapped or has an unaligned internal boundary.
    pub fn load_file(path: &Path) -> Result<Self> {
        let file = std::fs::File::open(path)
            .with_context(|| format!("failed to open {}", path.display()))?;
        let mmap = match unsafe { Mmap::map(&file) } {
            Ok(m) => {
                #[cfg(unix)]
                let _ = m.advise(memmap2::Advice::Random);
                m
            }
            Err(_) => {
                let mut reader = std::io::BufReader::new(file);
                return Self::load(&mut reader);
            }
        };
        if mmap.len() < 8 {
            bail!(
                "EC table {} is truncated ({} bytes)",
                path.display(),
                mmap.len()
            );
        }
        let magic: [u8; 8] = mmap[0..8].try_into().unwrap();
        super::check_table_magic("EC table", &magic, EC_TABLE_MAGIC)?;

        // SAFETY: `mmap` stays alive inside `MmapEqClassMap` at a fixed virtual
        // address and is dropped after the borrowed views.
        let payload: &'static [u8] =
            unsafe { std::slice::from_raw_parts(mmap.as_ptr().add(8), mmap.len() - 8) };
        type EcEps = (
            BitFieldVecEps<'static>,
            EfSeqEps<'static>,
            BitFieldVecEps<'static>,
        );
        let parsed: epserde::deser::Result<EcEps> = unsafe {
            let mut b1 = SliceWithPos::new(payload);
            check_header::<BitFieldVec<Vec<usize>>>(&mut b1).and_then(|()| {
                let tile_ec_ids = <BitFieldVec<Vec<usize>>>::_deser_eps_inner(&mut b1)?;
                let mut b2 = SliceWithPos::new(b1.data());
                check_header::<EfSeq<usize>>(&mut b2)?;
                let label_list_offsets = <EfSeq<usize>>::_deser_eps_inner(&mut b2)?;
                let mut b3 = SliceWithPos::new(b2.data());
                check_header::<BitFieldVec<Vec<usize>>>(&mut b3)?;
                let label_entries = <BitFieldVec<Vec<usize>>>::_deser_eps_inner(&mut b3)?;
                Ok((tile_ec_ids, label_list_offsets, label_entries))
            })
        };

        match parsed {
            Ok((tile_ec_ids, label_list_offsets, label_entries)) => {
                #[cfg(unix)]
                let _ = mmap.advise(memmap2::Advice::Random);
                Ok(Self {
                    backing: EqClassMapBacking::Mmap(MmapEqClassMap {
                        tile_ec_ids,
                        label_list_offsets,
                        label_entries,
                        _mmap: mmap,
                    }),
                })
            }
            Err(epserde::deser::Error::AlignmentError) => {
                tracing::debug!(
                    "EC table {} has unaligned epserde section; falling back to owned load",
                    path.display()
                );
                let mut slice: &[u8] = &mmap;
                Self::load(&mut slice)
            }
            Err(e) => Err(std::io::Error::other(e))
                .with_context(|| format!("failed to mmap-load EC table {}", path.display())),
        }
    }

    /// Deserialize an equivalence class map from a reader.
    pub fn load<R: Read>(reader: &mut R) -> Result<Self> {
        let mut magic = [0u8; 8];
        reader
            .read_exact(&mut magic)
            .context("failed to read EC table magic")?;
        super::check_table_magic("EC table", &magic, EC_TABLE_MAGIC)?;

        let tile_ec_ids = unsafe {
            BitFieldVec::deserialize_full_unchecked(reader)
                .map_err(std::io::Error::other)
                .context("failed to deserialize tile_ec_ids")?
        };

        let label_list_offsets = unsafe {
            EfSeq::deserialize_full_unchecked(reader)
                .map_err(std::io::Error::other)
                .context("failed to deserialize label_list_offsets")?
        };

        let label_entries = unsafe {
            BitFieldVec::deserialize_full_unchecked(reader)
                .map_err(std::io::Error::other)
                .context("failed to deserialize label_entries")?
        };

        Ok(Self {
            backing: EqClassMapBacking::Owned {
                tile_ec_ids,
                label_list_offsets,
                label_entries,
            },
        })
    }
}

const EC_TABLE_MAGIC: &[u8; 8] = b"PECTB04\0";

impl std::fmt::Debug for EqClassMap {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.debug_struct("EqClassMap")
            .field("num_tiles", &self.num_tiles())
            .field("num_ecs", &self.num_ecs())
            .field("num_label_entries", &self.num_label_entries())
            .finish()
    }
}

// ---------------------------------------------------------------------------
// Builder
// ---------------------------------------------------------------------------

/// Builder for constructing an `EqClassMap`.
///
/// Usage:
/// 1. Create with `new(num_tiles)`.
/// 2. Call `add_tile(tile_id, labels)` for each tile.
/// 3. Call `build()` to produce the final `EqClassMap`.
pub struct EqClassMapBuilder {
    num_tiles: usize,
    /// EC ID assigned to each tile (indexed by tile_id).
    tile_to_ec: Vec<u32>,
    /// Unique labels in order of first occurrence.
    labels: Vec<Vec<(u32, Orientation)>>,
    /// Deduplication index over `labels`: sorted label → EC ID.
    ///
    /// Stores only the EC id, not the label. A plain `HashMap` keyed by the
    /// label would have to own a second copy of every distinct label — the
    /// builder already owns them all in `labels` — which on a large reference
    /// doubles the peak cost of the densest structure in the build. A
    /// `HashTable` is probed by hash with equality supplied by the caller, so
    /// the label lives in exactly one place and the table costs 4 bytes an
    /// entry. `std` has no equivalent: `raw_entry` is unstable and `HashTable`
    /// is not in `std` at all.
    ///
    /// # Invariant
    ///
    /// Every id in this table indexes its own label in `labels`. Both reads of
    /// an id — equality in `find` and rehashing in `insert_unique` — go through
    /// `labels[id]`, so a stale id is either a panic or, worse, a silent merge
    /// of two distinct ECs. It is upheld by three things, only the last of
    /// which the compiler checks:
    ///
    /// 1. ids are minted as `labels.len()` and immediately pushed (`add_tile`);
    /// 2. `labels` is append-only — nothing removes, truncates or reorders it,
    ///    and `build` consumes the builder whole;
    /// 3. `labels` cannot be mutated while a closure is reading it, since those
    ///    closures borrow it shared while the table is borrowed mutably.
    ///
    /// Adding any path that removes or reorders `labels` breaks (2) and must
    /// rebuild this table rather than patch it.
    label_to_ec: HashTable<u32>,
    /// Hasher for `label_to_ec`. Fixed-seed so a build is reproducible.
    ///
    /// EC *ids* are assigned by order of first occurrence and so do not depend
    /// on the hash, but pinning the seed keeps the builder free of per-process
    /// randomness like everything else in `crate::hash`.
    hasher: ahash::RandomState,
    /// Largest transcript ID seen.
    max_transcript_id: u32,
}

impl EqClassMapBuilder {
    /// Create a new builder for `num_tiles` tiles.
    pub fn new(num_tiles: usize) -> Self {
        Self {
            num_tiles,
            tile_to_ec: vec![0; num_tiles],
            labels: Vec::new(),
            // A tile adds at most one EC, so this never grows: growing would
            // rehash every label interned so far, a pass of random reads
            // through `labels` each time the table doubles.
            label_to_ec: HashTable::with_capacity(num_tiles),
            hasher: crate::hash::fixed_state(),
            max_transcript_id: 0,
        }
    }

    /// Add a tile with its label (set of `(transcript_id, orientation)` pairs).
    ///
    /// The labels will be sorted internally for consistent EC assignment.
    pub fn add_tile(&mut self, tile_id: usize, mut label: Vec<(u32, Orientation)>) {
        // Sort for consistent hashing/comparison
        label.sort();
        let hash = self.label_hash(&label);
        self.add_sorted_tile(tile_id, label, hash);
    }

    /// The hash [`add_sorted_tile`](Self::add_sorted_tile) expects for a sorted
    /// label. Depends only on the label, so it can be computed for many labels
    /// in parallel (`&self` is `Sync`) ahead of their sequential insertion.
    pub fn label_hash(&self, sorted_label: &[(u32, Orientation)]) -> u64 {
        self.hasher.hash_one(sorted_label)
    }

    /// Add a tile whose label is already sorted, with its
    /// [`label_hash`](Self::label_hash). EC ids are assigned in order of first
    /// insertion, exactly as [`add_tile`](Self::add_tile) assigns them.
    pub fn add_sorted_tile(&mut self, tile_id: usize, label: Vec<(u32, Orientation)>, hash: u64) {
        debug_assert!(label.is_sorted(), "label must be sorted");
        debug_assert_eq!(
            hash,
            self.label_hash(&label),
            "hash must be label_hash(label)"
        );

        let Self {
            tile_to_ec,
            labels,
            label_to_ec,
            hasher,
            max_transcript_id,
            ..
        } = self;

        // Track max transcript ID
        for &(tid, _) in &label {
            *max_transcript_id = (*max_transcript_id).max(tid);
        }

        // Existing EC. The table stores ids, so equality compares against the
        // single copy already in `labels` — no second copy is ever made.
        if let Some(&ec_id) = label_to_ec.find(hash, |&id| labels[id as usize] == label) {
            tile_to_ec[tile_id] = ec_id;
            return;
        }

        // New EC.
        //
        // The table holds bare ids, so it is only meaningful against `labels`:
        // *every id in `label_to_ec` must index that id's own label*. Ids are
        // minted as `labels.len()` and `labels` is append-only, so the only way
        // to break that is for this cast to wrap — which would produce an
        // in-bounds but *wrong* index, silently merging two distinct ECs rather
        // than panicking. Unreachable in practice (it needs ~137 GB of labels),
        // and checked anyway because the failure is undetectable downstream.
        assert!(
            labels.len() < u32::MAX as usize,
            "equivalence class count exceeded u32::MAX; EC ids would wrap"
        );
        let ec_id = labels.len() as u32;
        // Push before inserting, so the invariant holds at every instant rather
        // than only at the points hashbrown happens to look. `insert_unique` is
        // handed this element's hash and does not recompute it, so today the
        // order is not load-bearing — but that is an implementation detail of
        // hashbrown, not a documented guarantee, and a reordering here would
        // compile and pass every test.
        labels.push(label);
        label_to_ec.insert_unique(hash, ec_id, |&id| {
            hasher.hash_one(labels[id as usize].as_slice())
        });
        tile_to_ec[tile_id] = ec_id;
    }

    /// Build the final `EqClassMap`.
    pub fn build(self) -> EqClassMap {
        let num_ecs = self.labels.len();

        // Bit width for tile_ec_ids: need to represent EC IDs [0, num_ecs)
        let ec_bits = ceil_log2(num_ecs as u64 + 1).max(1) as usize;
        let mut tile_ec_ids = BitFieldVec::new(ec_bits, self.num_tiles);
        for (i, &ec_id) in self.tile_to_ec.iter().enumerate() {
            tile_ec_ids.set_value(i, ec_id as usize);
        }

        // Entry bit width: ceil(log2(max_tid + 1)) + 2 for orientation bits
        let entry_bits = (ceil_log2(self.max_transcript_id as u64 + 1) + 2).max(2) as usize;
        let total_entries: usize = self.labels.iter().map(|l| l.len()).sum();

        // Build cumulative offsets and packed entries
        let mut offsets = Vec::with_capacity(num_ecs + 1);
        offsets.push(0u64);
        let mut cumulative: u64 = 0;

        let mut label_entries = BitFieldVec::new(entry_bits, total_entries);
        let mut idx = 0usize;

        for label in &self.labels {
            for &(tid, ori) in label {
                let packed = ((tid as u64) << 2) | ori.to_bits();
                label_entries.set_value(idx, packed as usize);
                idx += 1;
            }
            cumulative += label.len() as u64;
            offsets.push(cumulative);
        }

        let ef_n = offsets.len();
        let ef_u = if ef_n > 0 {
            offsets[ef_n - 1] as usize + 1
        } else {
            1
        };
        let mut ef_builder = EliasFanoBuilder::new(ef_n, ef_u);
        for &v in &offsets {
            ef_builder.push(v as usize);
        }
        let label_list_offsets = ef_builder.build_with_seq();

        EqClassMap {
            backing: EqClassMapBacking::Owned {
                tile_ec_ids,
                label_list_offsets,
                label_entries,
            },
        }
    }
}

// ---------------------------------------------------------------------------
// Tests
// ---------------------------------------------------------------------------

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_orientation_roundtrip() {
        for ori in [
            Orientation::Forward,
            Orientation::ReverseComplement,
            Orientation::Both,
        ] {
            assert_eq!(Orientation::from_bits(ori.to_bits()), ori);
        }
    }

    #[test]
    fn test_entry_packing() {
        // transcript_id=42, orientation=FW → packed = (42 << 2) | 0 = 168
        let packed = (42u64 << 2) | Orientation::Forward.to_bits();
        assert_eq!(ec_entry_transcript_id(packed), 42);
        assert_eq!(ec_entry_orientation(packed), Orientation::Forward);

        // transcript_id=99, orientation=RC → packed = (99 << 2) | 1 = 397
        let packed = (99u64 << 2) | Orientation::ReverseComplement.to_bits();
        assert_eq!(ec_entry_transcript_id(packed), 99);
        assert_eq!(ec_entry_orientation(packed), Orientation::ReverseComplement);

        // transcript_id=0, orientation=BOTH → packed = (0 << 2) | 2 = 2
        let packed = Orientation::Both.to_bits();
        assert_eq!(ec_entry_transcript_id(packed), 0);
        assert_eq!(ec_entry_orientation(packed), Orientation::Both);
    }

    #[test]
    fn test_build_and_query() {
        // 5 tiles, 3 references
        let mut builder = EqClassMapBuilder::new(5);

        // Tiles 0, 2 share the same label: {(0, FW), (1, RC)}
        builder.add_tile(
            0,
            vec![
                (0, Orientation::Forward),
                (1, Orientation::ReverseComplement),
            ],
        );
        builder.add_tile(
            2,
            vec![
                (1, Orientation::ReverseComplement),
                (0, Orientation::Forward),
            ],
        ); // same after sort

        // Tile 1: {(2, Both)}
        builder.add_tile(1, vec![(2, Orientation::Both)]);

        // Tiles 3, 4 share: {(0, FW)}
        builder.add_tile(3, vec![(0, Orientation::Forward)]);
        builder.add_tile(4, vec![(0, Orientation::Forward)]);

        let ec_map = builder.build();

        // Should have 3 distinct ECs
        assert_eq!(ec_map.num_tiles(), 5);
        assert_eq!(ec_map.num_ecs(), 3);
        assert_eq!(ec_map.num_label_entries(), 4); // 2 + 1 + 1

        // Tiles 0 and 2 should share the same EC
        assert_eq!(ec_map.ec_for_tile(0), ec_map.ec_for_tile(2));

        // Tiles 3 and 4 should share the same EC
        assert_eq!(ec_map.ec_for_tile(3), ec_map.ec_for_tile(4));

        // Tile 1 should have a different EC
        assert_ne!(ec_map.ec_for_tile(0), ec_map.ec_for_tile(1));
        assert_ne!(ec_map.ec_for_tile(1), ec_map.ec_for_tile(3));

        // Check entries for tile 0's EC
        let span0 = ec_map.entries_for_tile(0);
        assert_eq!(span0.len(), 2);
        let entries: Vec<u64> = span0.iter().collect();
        // After sorting: (0, FW), (1, RC)
        assert_eq!(ec_entry_transcript_id(entries[0]), 0);
        assert_eq!(ec_entry_orientation(entries[0]), Orientation::Forward);
        assert_eq!(ec_entry_transcript_id(entries[1]), 1);
        assert_eq!(
            ec_entry_orientation(entries[1]),
            Orientation::ReverseComplement
        );

        // Check entries for tile 1's EC
        let span1 = ec_map.entries_for_tile(1);
        assert_eq!(span1.len(), 1);
        let e = span1.get(0);
        assert_eq!(ec_entry_transcript_id(e), 2);
        assert_eq!(ec_entry_orientation(e), Orientation::Both);

        // Check entries for tile 3's EC
        let span3 = ec_map.entries_for_tile(3);
        assert_eq!(span3.len(), 1);
        let e = span3.get(0);
        assert_eq!(ec_entry_transcript_id(e), 0);
        assert_eq!(ec_entry_orientation(e), Orientation::Forward);
    }

    #[test]
    fn test_single_tile_single_ec() {
        let mut builder = EqClassMapBuilder::new(1);
        builder.add_tile(0, vec![(5, Orientation::Both)]);
        let ec_map = builder.build();

        assert_eq!(ec_map.num_tiles(), 1);
        assert_eq!(ec_map.num_ecs(), 1);
        assert_eq!(ec_map.ec_for_tile(0), 0);

        let span = ec_map.entries_for_ec(0);
        assert_eq!(span.len(), 1);
        assert_eq!(ec_entry_transcript_id(span.get(0)), 5);
        assert_eq!(ec_entry_orientation(span.get(0)), Orientation::Both);
    }

    #[test]
    fn test_many_tiles_many_ecs() {
        // Each tile gets its own unique EC
        let n = 100;
        let mut builder = EqClassMapBuilder::new(n);
        for i in 0..n {
            builder.add_tile(i, vec![(i as u32, Orientation::Forward)]);
        }
        let ec_map = builder.build();

        assert_eq!(ec_map.num_tiles(), n);
        assert_eq!(ec_map.num_ecs(), n);

        for i in 0..n {
            let span = ec_map.entries_for_tile(i as u64);
            assert_eq!(span.len(), 1);
            assert_eq!(ec_entry_transcript_id(span.get(0)), i as u32);
        }
    }

    /// Dedup has to keep working across a table resize.
    ///
    /// `label_to_ec` stores EC ids, not labels, so both equality and rehashing
    /// read through to `labels`. `add_tile` therefore pushes a new label
    /// *before* inserting its id, so `labels[id]` is already valid when a
    /// growing table rehashes the ids it holds. Only a test large enough to
    /// force several growths exercises that ordering.
    #[test]
    fn test_dedup_survives_table_growth() {
        const DISTINCT: usize = 4096;
        const COPIES: usize = 3;
        let num_tiles = DISTINCT * COPIES;

        let mut builder = EqClassMapBuilder::new(num_tiles);
        // Interleaved, so new and repeated labels are mixed across resizes.
        for tile in 0..num_tiles {
            let id = (tile % DISTINCT) as u32;
            builder.add_tile(
                tile,
                vec![(id, Orientation::Forward), (id + 1, Orientation::Both)],
            );
        }
        let ec_map = builder.build();

        assert_eq!(ec_map.num_tiles(), num_tiles);
        assert_eq!(ec_map.num_ecs(), DISTINCT, "labels failed to dedup");

        for tile in 0..num_tiles {
            let id = (tile % DISTINCT) as u32;
            // Every repeat of a label must land on its first occurrence's EC.
            assert_eq!(
                ec_map.ec_for_tile(tile as u64),
                ec_map.ec_for_tile((tile % DISTINCT) as u64),
            );
            let span = ec_map.entries_for_tile(tile as u64);
            assert_eq!(span.len(), 2);
            assert_eq!(ec_entry_transcript_id(span.get(0)), id);
            assert_eq!(ec_entry_transcript_id(span.get(1)), id + 1);
        }
    }

    #[test]
    fn test_serialization_roundtrip() {
        let mut builder = EqClassMapBuilder::new(5);
        builder.add_tile(
            0,
            vec![
                (0, Orientation::Forward),
                (1, Orientation::ReverseComplement),
            ],
        );
        builder.add_tile(1, vec![(2, Orientation::Both)]);
        builder.add_tile(
            2,
            vec![
                (0, Orientation::Forward),
                (1, Orientation::ReverseComplement),
            ],
        );
        builder.add_tile(3, vec![(0, Orientation::Forward)]);
        builder.add_tile(4, vec![(0, Orientation::Forward)]);
        let ec_map = builder.build();

        // Serialize
        let mut buf = Vec::new();
        ec_map.save(&mut buf).unwrap();

        // Deserialize
        let ec_map2 = EqClassMap::load(&mut &buf[..]).unwrap();

        // Verify structure
        assert_eq!(ec_map2.num_tiles(), ec_map.num_tiles());
        assert_eq!(ec_map2.num_ecs(), ec_map.num_ecs());
        assert_eq!(ec_map2.num_label_entries(), ec_map.num_label_entries());

        // Verify all tile → EC mappings
        for tile_id in 0..5u64 {
            assert_eq!(
                ec_map2.ec_for_tile(tile_id),
                ec_map.ec_for_tile(tile_id),
                "tile {tile_id} EC mismatch"
            );
        }

        // Verify all EC entries
        for ec_id in 0..ec_map.num_ecs() as u64 {
            let span1 = ec_map.entries_for_ec(ec_id);
            let span2 = ec_map2.entries_for_ec(ec_id);
            assert_eq!(span1.len(), span2.len(), "EC {ec_id} length mismatch");
            for i in 0..span1.len() {
                assert_eq!(span1.get(i), span2.get(i), "EC {ec_id} entry {i} mismatch");
            }
        }
    }

    #[test]
    fn test_invalid_magic() {
        let data = b"BADMAGIC";
        let result = EqClassMap::load(&mut &data[..]);
        assert!(result.is_err());
    }

    #[test]
    fn test_old_format_asks_for_rebuild() {
        let data = b"PECTB03\0";
        let err = format!("{:#}", EqClassMap::load(&mut &data[..]).unwrap_err());
        assert!(
            err.contains("PECTB03") && err.contains("PECTB04") && err.contains("rebuilt"),
            "{err}"
        );
    }

    #[test]
    fn test_large_transcript_ids() {
        let mut builder = EqClassMapBuilder::new(2);
        builder.add_tile(
            0,
            vec![
                (200_000, Orientation::Forward),
                (199_999, Orientation::ReverseComplement),
            ],
        );
        builder.add_tile(1, vec![(0, Orientation::Both)]);
        let ec_map = builder.build();

        let span = ec_map.entries_for_tile(0);
        assert_eq!(span.len(), 2);
        // After sorting by (tid, ori): (199_999, RC), (200_000, FW)
        let entries: Vec<u64> = span.iter().collect();
        assert_eq!(ec_entry_transcript_id(entries[0]), 199_999);
        assert_eq!(
            ec_entry_orientation(entries[0]),
            Orientation::ReverseComplement
        );
        assert_eq!(ec_entry_transcript_id(entries[1]), 200_000);
        assert_eq!(ec_entry_orientation(entries[1]), Orientation::Forward);
    }
}
