//! HitSearcher — k-mer hit collection engine.
//!
//! Given a read sequence, scans k-mers, looks them up in the dictionary, and
//! produces a list of `(read_position, ProjectedHits)` pairs. The algorithm
//! matches the C++ `hit_searcher` implementation (same output).
//!
//! Two modes:
//! - **PERMISSIVE**: skips along contigs using SPSS verification, with binary
//!   search midpoint recovery.
//! - **STRICT**: queries every valid k-mer position, with contig extension via
//!   SPSS comparison.
//!
//! C++ reference: `piscem-cpp/include/hit_searcher.hpp`,
//! `piscem-cpp/src/hit_searcher.cpp`.

use sshash_lib::{Kmer, KmerBits, KmerDictionary};

use crate::index::contig_table::{ContigTable, ContigTableLike};
use crate::index::reference_index::ReferenceIndex;
use crate::mapping::projected_hits::ProjectedHits;
use crate::mapping::streaming_query::PiscemStreamingQuery;

// ---------------------------------------------------------------------------
// SkippingStrategy
// ---------------------------------------------------------------------------

/// Strategy for how the hit searcher advances along a read.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum SkippingStrategy {
    /// Query every k-mer position; walk contigs via SPSS comparison.
    Strict,
    /// Skip along contigs using SPSS verification with binary search fallback.
    Permissive,
}

// ---------------------------------------------------------------------------
// KmerMatchType
// ---------------------------------------------------------------------------

/// Result of comparing a read k-mer against a reference k-mer from the SPSS.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[allow(clippy::enum_variant_names)]
pub(crate) enum KmerMatchType {
    /// No match: k-mers are distinct.
    NoMatch,
    /// Identity match: ref k-mer equals the forward read k-mer.
    IdentityMatch,
    /// Twin match: ref k-mer equals the reverse complement of the read k-mer.
    TwinMatch,
}

// ---------------------------------------------------------------------------
// Helpers
// ---------------------------------------------------------------------------

/// 256-bit membership bitmap for `A, C, G, T, a, c, g, t`.
///
/// `VALID_BASE[b >> 6] >> (b & 63)` replaces an 8-way `matches!` chain in the
/// per-position hot path (`ReadKmerIter::advance` was ~8.5% of mapping cycles).
static VALID_BASE: [u64; 4] = {
    let mut t = [0u64; 4];
    let mut i = 0;
    while i < 8 {
        let b = b"ACGTacgt"[i];
        t[(b >> 6) as usize] |= 1u64 << (b & 63);
        i += 1;
    }
    t
};

/// Check if a byte is a valid DNA base (A, C, G, T, case-insensitive).
#[inline(always)]
fn is_valid_base(b: u8) -> bool {
    (VALID_BASE[(b >> 6) as usize] >> (b & 63)) & 1 != 0
}

/// Check if a k-mer byte slice is a homopolymer (all bases identical).
#[inline]
pub(crate) fn is_homopolymer(kmer: &[u8]) -> bool {
    if kmer.is_empty() {
        return false;
    }
    let first = kmer[0];
    let n = kmer.len();
    if n < 8 {
        return kmer.iter().all(|&b| b == first);
    }
    // Compare 8 bytes at a time against `first` broadcast, the last load
    // overlapping, and test once at the end: an early-exit byte loop
    // mispredicts its exit on nearly every (non-homopolymer) k-mer.
    let pattern = u64::from(first) * 0x0101_0101_0101_0101;
    let word = |i: usize| u64::from_le_bytes(kmer[i..i + 8].try_into().unwrap());
    let mut diff = word(n - 8) ^ pattern;
    let mut i = 0;
    while i + 8 <= n {
        diff |= word(i) ^ pattern;
        i += 8;
    }
    diff == 0
}

// ---------------------------------------------------------------------------
// ReadKmerIter
// ---------------------------------------------------------------------------

/// Iterator over valid k-mer positions in a read, handling N characters.
///
/// `Clone` for save/restore during PERMISSIVE skip-and-fallback (matching the
/// C++ `kit_tmp`/`kit_swap` pattern).
#[derive(Clone)]
pub(crate) struct ReadKmerIter<'a> {
    read: &'a [u8],
    k: usize,
    /// Current start position of the k-mer window. When exhausted,
    /// `pos + k > read.len()`.
    pos: i32,
    /// Index of the last non-ACGT byte seen so far (init: -1).
    last_invalid: i32,
    /// Rolling forward k-mer (2-bit encoded, position 0 at bits[0:1]).
    fw: u64,
    /// Rolling reverse-complement k-mer.
    rc: u64,
    /// Precomputed: 2 * (k - 1), shift amount for inserting new base at top.
    fw_shift: u32,
    /// Precomputed: (1 << 2k) - 1, mask for keeping only k bases in RC.
    rc_mask: u64,
    /// Precomputed: `read.len() - k`, the last position with a full window.
    /// Negative when the read is shorter than `k`, which reads as "exhausted"
    /// for the initial `pos == 0`. Lets `is_exhausted` be a single compare
    /// instead of reloading `read.len()` and redoing the addition every call.
    max_pos: i32,
}

impl<'a> ReadKmerIter<'a> {
    /// Encode a single base to 2-bit (ACTG: A=00, C=01, T=10, G=11).
    #[inline(always)]
    fn encode(b: u8) -> u64 {
        ((b >> 1) & 3) as u64
    }

    /// Complement a 2-bit encoded base (A<->T, C<->G).
    #[inline(always)]
    fn complement(b: u64) -> u64 {
        b ^ 0x2
    }

    /// Roll the forward and RC k-mer words by one base.
    #[inline(always)]
    fn roll(&mut self, new_base: u8) {
        let b = Self::encode(new_base);
        self.fw = (self.fw >> 2) | (b << self.fw_shift);
        self.rc = ((self.rc << 2) | Self::complement(b)) & self.rc_mask;
    }

    /// Build fw/rc words from scratch at the current position.
    ///
    /// `fw` is packed in a single forward pass over the window subslice (which
    /// lets the bounds check hoist out of the loop). `rc` is then *derived* from
    /// `fw` rather than re-read base-by-base from the read: the reverse
    /// complement is the per-2-bit-group reversal of `fw` with each group
    /// complemented, which is a single `reverse_bits` (RBIT) plus a few masks
    /// instead of a second k-length pass of loads/encodes. Bit-identical to the
    /// per-base construction (verified by `test_build_words_rc_matches_per_base`).
    fn build_kmer_words(&mut self) {
        let start = self.pos as usize;
        let window = &self.read[start..start + self.k];
        let mut fw = 0u64;
        for (i, &b) in window.iter().enumerate() {
            fw |= Self::encode(b) << (2 * i);
        }
        self.fw = fw;
        self.rc = Self::reverse_complement_word(fw, self.k);
    }

    /// Reverse-complement a 2-bit-packed forward k-mer word of `k` bases.
    ///
    /// Reverses the order of the `k` low 2-bit groups (via `reverse_bits` plus
    /// an intra-group bit swap) and complements each group (`^ 0b10`).
    #[inline(always)]
    fn reverse_complement_word(fw: u64, k: usize) -> u64 {
        let two_k = 2 * k;
        let r = fw.reverse_bits();
        // Undo the within-group bit swap introduced by the full bit reversal.
        let r = ((r & 0x5555_5555_5555_5555) << 1) | ((r >> 1) & 0x5555_5555_5555_5555);
        // Drop the high padding so the k groups land in the low 2k bits.
        let r = r >> (64 - two_k);
        // Complement every 2-bit base (A<->T, C<->G) across the low 2k bits.
        let comp_mask = 0xAAAA_AAAA_AAAA_AAAA_u64 >> (64 - two_k);
        r ^ comp_mask
    }

    /// Create a new iterator. Positions at the first valid k-mer window.
    pub fn new(read: &'a [u8], k: usize) -> Self {
        let mut iter = Self {
            read,
            k,
            pos: 0,
            last_invalid: -1,
            fw: 0,
            rc: 0,
            fw_shift: (2 * (k - 1)) as u32,
            rc_mask: (1u64 << (2 * k)) - 1,
            max_pos: read.len() as i32 - k as i32,
        };
        // Find the first valid window. `find_next_valid` scans the entire
        // initial window `[0, k-1]` from `last_invalid + 1 == 0`, so a separate
        // pre-scan of the first k-1 bases would just re-read the same bytes
        // (the window was traversed twice per read). It is omitted here.
        iter.find_next_valid();
        // Build k-mer words at the first valid position.
        if !iter.is_exhausted() {
            iter.build_kmer_words();
        }
        iter
    }

    /// Whether the iterator is past the last valid k-mer position.
    ///
    /// Equivalent to `pos + k > read.len()`, precomputed as `pos > read.len() - k`.
    #[inline(always)]
    pub fn is_exhausted(&self) -> bool {
        self.pos > self.max_pos
    }

    /// Current k-mer start position on the read.
    #[inline]
    pub fn pos(&self) -> i32 {
        self.pos
    }

    /// Byte slice of the current k-mer window. Only valid when not exhausted.
    #[inline]
    pub fn kmer_bytes(&self) -> &'a [u8] {
        let start = self.pos as usize;
        &self.read[start..start + self.k]
    }

    /// Forward k-mer word (2-bit encoded).
    #[inline]
    #[allow(dead_code)]
    pub fn fw_word(&self) -> u64 {
        self.fw
    }

    /// Reverse-complement k-mer word (2-bit encoded).
    #[inline]
    #[allow(dead_code)]
    pub fn rc_word(&self) -> u64 {
        self.rc
    }

    /// Compare rolling k-mer against a reference k-mer (uint64).
    /// O(1) — no parsing needed.
    #[inline]
    pub fn is_equivalent(&self, ref_kmer_bits: u64) -> KmerMatchType {
        if ref_kmer_bits == self.fw {
            KmerMatchType::IdentityMatch
        } else if ref_kmer_bits == self.rc {
            KmerMatchType::TwinMatch
        } else {
            KmerMatchType::NoMatch
        }
    }

    /// Advance by one base. Returns the actual distance moved (may be > 1
    /// if N characters are skipped).
    pub fn advance(&mut self) -> i32 {
        let old_pos = self.pos;
        self.pos += 1;
        // Check the new rightmost base entering the window.
        let new_right = self.pos as usize + self.k - 1;
        if new_right < self.read.len() && !is_valid_base(self.read[new_right]) {
            self.last_invalid = new_right as i32;
        }
        // If the window contains an invalid base, find the next valid window.
        if self.last_invalid >= self.pos {
            self.pos = self.last_invalid + 1;
            self.find_next_valid();
            if !self.is_exhausted() {
                self.build_kmer_words();
            }
        } else if !self.is_exhausted() {
            self.roll(self.read[new_right]);
        }
        self.pos - old_pos
    }

    /// Advance by `n` bases. Returns the actual distance moved (may be > n
    /// if N characters are skipped).
    ///
    /// For small n, rolls incrementally. For large n (> k), rebuilds from
    /// scratch at the target — O(k) instead of O(n).
    pub fn advance_by(&mut self, n: i32) -> i32 {
        if n <= 0 || self.is_exhausted() {
            return 0;
        }
        let old_pos = self.pos;

        if n as usize <= self.k {
            // Small skip: roll incrementally
            for _ in 0..n {
                self.advance();
                if self.is_exhausted() {
                    break;
                }
            }
        } else {
            // Large skip: jump and rebuild from scratch
            let target = self.pos + n;
            self.pos = target;
            // Check for Ns in the new window
            let window_end = self.pos as usize + self.k;
            if window_end > self.read.len() {
                // Past the end — find last valid position by scanning back
                self.pos = target;
                if self.pos as usize + self.k > self.read.len() {
                    // Try to find valid position before the end
                    self.find_next_valid();
                    if self.is_exhausted() {
                        return self.read.len() as i32 - old_pos;
                    }
                }
            }
            // Scan for Ns in [pos, pos+k)
            let start = self.pos as usize;
            let end = (start + self.k).min(self.read.len());
            let mut last_inv = self.last_invalid;
            for (offset, &base) in self.read[start..end].iter().enumerate() {
                if !is_valid_base(base) {
                    last_inv = (start + offset) as i32;
                }
            }
            self.last_invalid = last_inv;
            if self.last_invalid >= self.pos {
                self.pos = self.last_invalid + 1;
                self.find_next_valid();
            }
            if !self.is_exhausted() {
                self.build_kmer_words();
            }
        }
        self.pos - old_pos
    }

    /// Number of steps `s` in `0..=max_steps` such that every window from
    /// `pos` to `pos + s` holds only valid bases and matches its reference
    /// k-mer in one orientation: `ref_at(j)`, the reference k-mer the window
    /// at `pos + j` is compared with (2-bit words, like `fw`), equal to the
    /// window (`direction > 0`) or to its reverse complement (`direction < 0`).
    /// The reference must advance with the read in that orientation: one base
    /// per step, forward or backward. `0` when the current window itself does
    /// not match.
    ///
    /// Probes every `k` steps: matching windows `pos + j` and `pos + j + k`
    /// cover every window between them, and the first mismatching base of a
    /// failed probe gives the last matching window.
    #[inline]
    fn matching_steps(&self, max_steps: i32, direction: i32, ref_at: impl Fn(i32) -> u64) -> i32 {
        let expected = |fw: u64| {
            if direction > 0 {
                fw
            } else {
                Self::reverse_complement_word(fw, self.k)
            }
        };
        if expected(self.fw) != ref_at(0) {
            return 0;
        }
        let k = self.k as i32;
        let start = self.pos as usize;
        let mut s = 0;
        while s < max_steps {
            let mut j = (s + k).min(max_steps);
            // Validate only the new bases covered by this probe. An early
            // mismatch must not force a scan of the unread contig suffix.
            let entering = &self.read[start + self.k + s as usize..start + self.k + j as usize];
            let invalid = entering.iter().position(|&b| !is_valid_base(b));
            if let Some(e) = invalid {
                j = s + e as i32;
                if j == s {
                    return s;
                }
            }
            let w = &self.read[start + j as usize..start + j as usize + self.k];
            let mut fw = 0u64;
            for (i, &b) in w.iter().enumerate() {
                fw |= Self::encode(b) << (2 * i);
            }
            let x = expected(fw) ^ ref_at(j);
            if x == 0 {
                s = j;
                if invalid.is_some() {
                    return s;
                }
                continue;
            }
            // Offset in the window of the first read base that mismatches:
            // the lowest 2-bit group forward, the highest one reversed. The
            // bases up to `s + k` matched already, so the result is >= `s`.
            let first_bad = if direction > 0 {
                x.trailing_zeros() as i32 / 2
            } else {
                k - 1 - (63 - x.leading_zeros() as i32) / 2
            };
            return j + first_bad - k;
        }
        max_steps
    }

    /// Move `n` positions forward inside a stretch known to hold only valid
    /// bases (as [`Self::matching_steps`] checks), rebuilding the words.
    #[inline]
    fn jump_forward(&mut self, n: i32) {
        self.pos += n;
        self.build_kmer_words();
    }

    /// Scan forward from the current position to find the next valid k-mer
    /// window (one with no invalid bases).
    fn find_next_valid(&mut self) {
        let read_len = self.read.len() as i32;
        let k = self.k as i32;

        loop {
            if self.pos + k > read_len {
                break; // exhausted
            }
            // Jump past any known invalid base that's inside the current window.
            if self.last_invalid >= self.pos {
                self.pos = self.last_invalid + 1;
                if self.pos + k > read_len {
                    break;
                }
            }
            // Scan from our scan frontier to the end of the current window.
            let scan_from = ((self.last_invalid + 1).max(self.pos)) as usize;
            let scan_to = (self.pos + k - 1) as usize;

            let mut found_invalid = false;
            for i in scan_from..=scan_to {
                if !is_valid_base(self.read[i]) {
                    self.last_invalid = i as i32;
                    found_invalid = true;
                    break;
                }
            }
            if !found_invalid {
                return; // Window is valid.
            }
            // Found invalid: loop will jump past it on next iteration.
        }
    }
}

// ---------------------------------------------------------------------------
// HitSearcher
// ---------------------------------------------------------------------------

/// Core k-mer hit collection engine.
///
/// Given a read sequence, scans k-mers, looks them up in the dictionary, and
/// produces a list of `(read_position, ProjectedHits)` pairs.
pub struct HitSearcher<
    'idx,
    D: KmerDictionary = sshash_lib::Dictionary,
    C: ContigTableLike = ContigTable,
> {
    index: &'idx ReferenceIndex<D, C>,
    k: usize,
    alt_skip: u32,
    left_hits: Vec<(i32, ProjectedHits<'idx>)>,
    right_hits: Vec<(i32, ProjectedHits<'idx>)>,
}

impl<'idx, D: KmerDictionary, C: ContigTableLike> HitSearcher<'idx, D, C> {
    /// Create a new hit searcher for the given index.
    pub fn new(index: &'idx ReferenceIndex<D, C>) -> Self {
        Self {
            k: index.k(),
            index,
            alt_skip: 3,
            left_hits: Vec::new(),
            right_hits: Vec::new(),
        }
    }

    /// Set the alternative skip amount (used on misses before the first hit).
    pub fn set_alt_skip(&mut self, n: u32) {
        self.alt_skip = n;
    }

    /// Clear all collected hits.
    pub fn clear(&mut self) {
        self.left_hits.clear();
        self.right_hits.clear();
    }

    /// Access the left-end hits.
    pub fn left_hits(&self) -> &[(i32, ProjectedHits<'idx>)] {
        &self.left_hits
    }

    /// Access the right-end hits.
    pub fn right_hits(&self) -> &[(i32, ProjectedHits<'idx>)] {
        &self.right_hits
    }

    /// K-mer size.
    pub fn k(&self) -> usize {
        self.k
    }

    /// Reference to the underlying index.
    pub fn index(&self) -> &'idx ReferenceIndex<D, C> {
        self.index
    }

    /// Collect raw k-mer hits by querying every valid k-mer position.
    ///
    /// Unlike STRICT/PERMISSIVE modes, this queries the index at every single
    /// k-mer position independently — no contig-walking or SPSS verification.
    /// Used by scATAC mapping (matching C++ `get_raw_hits_sketch_everykmer`).
    ///
    /// Populates either `left_hits` or `right_hits` depending on `is_left`.
    /// Returns `true` if at least one hit was found.
    pub fn get_raw_hits_sketch_everykmer<const K: usize>(
        &mut self,
        read: &[u8],
        query: &mut PiscemStreamingQuery<'_, K, D>,
        is_left: bool,
    ) -> bool
    where
        Kmer<K>: KmerBits,
    {
        query.reset();

        let raw_hits = if is_left {
            &mut self.left_hits
        } else {
            &mut self.right_hits
        };
        raw_hits.clear();

        let index = self.index;
        let k = self.k;
        let mut iter = ReadKmerIter::new(read, k);

        while !iter.is_exhausted() {
            let kmer_bytes = iter.kmer_bytes();
            let read_pos = iter.pos();

            let result = query.lookup_at(kmer_bytes, read_pos);

            if let Some(phit) = index.resolve_lookup(&result)
                && !phit.is_empty()
            {
                raw_hits.push((read_pos, phit));
            }

            iter.advance();
        }

        !raw_hits.is_empty()
    }

    /// Collect raw k-mer hits from `read` using the given strategy.
    ///
    /// Populates either `left_hits` or `right_hits` depending on `is_left`.
    /// Returns `true` if at least one hit was found.
    pub fn get_raw_hits_sketch<const K: usize>(
        &mut self,
        read: &[u8],
        query: &mut PiscemStreamingQuery<'_, K, D>,
        strategy: SkippingStrategy,
        is_left: bool,
    ) -> bool
    where
        Kmer<K>: KmerBits,
    {
        // Reset streaming query state for this new read.
        query.reset();

        let raw_hits = if is_left {
            &mut self.left_hits
        } else {
            &mut self.right_hits
        };
        raw_hits.clear();

        let index = self.index;
        let k = self.k;

        match strategy {
            SkippingStrategy::Strict => {
                let read_end_pos = read.len() as i32 - k as i32;
                let mut iter = ReadKmerIter::new(read, k);
                Self::walk_safely_until::<K>(index, &mut iter, query, read, read_end_pos, raw_hits);
            }
            SkippingStrategy::Permissive => {
                Self::collect_permissive::<K>(index, k, read, query, raw_hits);
            }
        }

        !raw_hits.is_empty()
    }

    // -----------------------------------------------------------------------
    // PERMISSIVE mode
    // -----------------------------------------------------------------------

    /// PERMISSIVE hit collection loop.
    ///
    /// Matches C++ `get_raw_hits_sketch` lines 914-1147.
    fn collect_permissive<const K: usize>(
        index: &'idx ReferenceIndex<D, C>,
        k_usize: usize,
        read: &[u8],
        query: &mut PiscemStreamingQuery<'_, K, D>,
        raw_hits: &mut Vec<(i32, ProjectedHits<'idx>)>,
    ) where
        Kmer<K>: KmerBits,
    {
        let k = k_usize as i32;
        let read_len = read.len() as i32;
        let mut iter = ReadKmerIter::new(read, k_usize);
        // Dictionaries that prefer pre-parsed bits (tiny-dict) are fed straight
        // from the iterator's rolling words; byte-oriented dicts (sshash) have
        // `PREFERS_BITS == false` and LLVM const-folds that branch away after
        // monomorphization.
        #[allow(non_snake_case)]
        let PREFERS_BITS: bool = <D::Query<'_, K> as sshash_lib::KmerStreamingQuery>::PREFERS_BITS;

        while !iter.is_exhausted() {
            let kmer_bytes = iter.kmer_bytes();
            let read_pos = iter.pos();

            // Skip homopolymers.
            if is_homopolymer(kmer_bytes) {
                iter.advance();
                continue;
            }

            // Query the index. Position tracking in PiscemStreamingQuery
            // auto-detects non-consecutive jumps and resets the engine,
            // while allowing the fast incremental path for stride-1 lookups.
            //
            // For dictionaries that prefer pre-parsed bits (tiny), feed the
            // iterator's rolling words straight through. `ReadKmerIter` already
            // maintains both the forward and reverse-complement 2-bit words in
            // exactly sshash's packing, so the canonical k-mer is `min(fw, rc)`
            // — no re-parse of the ASCII window and no second reverse
            // complement. For byte-oriented dictionaries (sshash) this branch
            // is monomorphized away.
            let result = if PREFERS_BITS {
                let fw_bits = iter.fw_word();
                let rc_bits = iter.rc_word();
                // `Kmer::canonical()` is `min(fw, rc)` and reports
                // `fw_is_canonical` as `fw == canonical`, i.e. `fw <= rc`.
                let (canon_bits, fw_is_canonical) = if fw_bits <= rc_bits {
                    (fw_bits, true)
                } else {
                    (rc_bits, false)
                };
                query.lookup_at_bits(canon_bits, fw_is_canonical, kmer_bytes, read_pos)
            } else {
                query.lookup_at(kmer_bytes, read_pos)
            };

            if let Some(phit) = index.resolve_lookup(&result) {
                if phit.is_empty() {
                    iter.advance();
                    continue;
                }

                // --- Hit found ---
                let c_start_pos = phit.global_pos() as i64 - phit.contig_pos() as i64;
                let c_end_pos = c_start_pos + phit.contig_len() as i64;
                let c_curr_pos_initial = phit.global_pos() as i64;

                // Record hit if advancing past all previous.
                if raw_hits.is_empty() || read_pos > raw_hits.last().unwrap().0 {
                    let mut proj_hit = phit.clone();
                    proj_hit.set_resulted_from_open_search(true);
                    raw_hits.push((read_pos, proj_hit));
                }

                // Compute skip direction and distance.
                let direction: i32;
                let dist_to_contig_end: i64;
                if phit.hit_fw_on_contig() {
                    direction = 1;
                    dist_to_contig_end = c_end_pos - (c_curr_pos_initial + k as i64);
                } else {
                    direction = -1;
                    dist_to_contig_end = phit.contig_pos() as i64;
                }

                let dist_to_read_end = (read_len - k) as i64 - read_pos as i64;
                let skip_dist = std::cmp::min(dist_to_read_end, dist_to_contig_end) as i32;

                if skip_dist > 1 {
                    // The skip paths below may jump, restore, or walk safely.
                    // `ReadKmerIter` rebuilds its own words on every jump, so
                    // there is no separate rolling state left to invalidate.
                    // Save backup iterator and contig position.
                    let backup_iter = iter.clone();
                    let backup_cpos = c_curr_pos_initial;
                    let mut c_curr_pos = c_curr_pos_initial;

                    // --- Neighbor check (advance by 1) ---
                    let neighbor_dist = iter.advance();
                    if iter.is_exhausted() {
                        continue;
                    }

                    if neighbor_dist < skip_dist {
                        let found_match = Self::check_direct_match::<K>(
                            index,
                            &iter,
                            read,
                            direction,
                            neighbor_dist,
                            &mut c_curr_pos,
                            &phit,
                            raw_hits,
                            false, // don't add hit
                        );
                        if !found_match {
                            // Go to top of loop; will do regular query at
                            // neighbor position.
                            continue;
                        } else {
                            // Restore backup for the actual skip.
                            iter = backup_iter.clone();
                            c_curr_pos = backup_cpos;
                        }
                    }

                    // --- Skip to target ---
                    let actual_dist = iter.advance_by(skip_dist);
                    if iter.is_exhausted() {
                        // Fall back to safe walk.
                        iter = backup_iter.clone();
                        iter.advance();
                        Self::walk_safely_until::<K>(
                            index,
                            &mut iter,
                            query,
                            read,
                            read_pos + skip_dist,
                            raw_hits,
                        );
                        continue;
                    }

                    let alt_iter = iter.clone();
                    let next_read_pos = iter.pos();

                    // --- Direct match at target ---
                    if actual_dist == skip_dist {
                        let found_match = Self::check_direct_match::<K>(
                            index,
                            &iter,
                            read,
                            direction,
                            skip_dist,
                            &mut c_curr_pos,
                            &phit,
                            raw_hits,
                            true, // add hit if successful
                        );
                        if found_match {
                            // Deliberately do *not* thread the anchor through to
                            // the streaming query here. It looks like an
                            // opportunity — the SPSS compare just confirmed this
                            // read k-mer against the anchor's unitig — but it
                            // cannot help, because `skip_dist` is
                            // `min(dist_to_read_end, dist_to_contig_end)` and so
                            // is always one of two *maxima*. A successful skip
                            // therefore always lands on a boundary:
                            //
                            //   contig-bound: the k-mer ends exactly at the
                            //     contig end (or, reversed, at contig_pos 0), so
                            //     the next position is off-contig and extension
                            //     must fail. A full search is genuinely required.
                            //   read-bound: the next `advance()` exhausts the
                            //     iterator, so no further lookup happens at all.
                            //
                            // Measured: of 16.7 M successful skips on 10x Flex,
                            // 100.0% were contig-bound; on PBMC/gencode, 56.8%
                            // contig-bound and 44.2% read-bound with the
                            // iterator exhausted immediately after. Neither case
                            // leaves an extendable position.
                            //
                            // The stale `prev_query_pos` that results is fine:
                            // the reset it triggers on the next lookup is
                            // correct, since the anchor is genuinely worthless
                            // there. This holds for both dictionary backends.
                            iter.advance();
                            continue;
                        }
                    }

                    // --- Index query at target ---
                    let alt_kmer_bytes = iter.kmer_bytes();
                    let alt_result = query.lookup_at(alt_kmer_bytes, iter.pos());
                    let alt_phit = index.resolve_lookup(&alt_result);
                    let alt_found = alt_phit.as_ref().is_some_and(|p| !p.is_empty());

                    if let Some(ref check_phit) = alt_phit
                        && !check_phit.is_empty()
                    {
                        let accept = check_phit.contig_id() == phit.contig_id()
                            && check_phit.hit_fw_on_contig() == phit.hit_fw_on_contig()
                            && if direction > 0 {
                                check_phit.contig_pos() > phit.contig_pos()
                            } else {
                                check_phit.contig_pos() < phit.contig_pos()
                            };

                        if accept {
                            let mut accepted = check_phit.clone();
                            accepted.set_resulted_from_open_search(false);
                            raw_hits.push((iter.pos(), accepted));
                            iter.advance();
                            continue;
                        }
                    }

                    // --- Binary search midpoint ---
                    let mut mid_acceptable = false;
                    if skip_dist > 4 {
                        let half_skip = skip_dist / 2;
                        let mut mid_iter = backup_iter.clone();
                        mid_iter.advance_by(half_skip);

                        if !mid_iter.is_exhausted() {
                            let mid_bytes = mid_iter.kmer_bytes();
                            let mid_result = query.lookup_at(mid_bytes, mid_iter.pos());
                            if let Some(mid_phit) = index.resolve_lookup(&mid_result)
                                && !mid_phit.is_empty()
                            {
                                if mid_phit.contig_id() == phit.contig_id() {
                                    // Matched first contig: add mid hit,
                                    // optionally add alt hit.
                                    let mut mp = mid_phit;
                                    mp.set_resulted_from_open_search(false);
                                    raw_hits.push((mid_iter.pos(), mp));
                                    if alt_found && let Some(ref ap) = alt_phit {
                                        let mut ap_clone = ap.clone();
                                        ap_clone.set_resulted_from_open_search(true);
                                        raw_hits.push((alt_iter.pos(), ap_clone));
                                    }
                                    mid_acceptable = true;
                                } else if alt_found
                                    && let Some(ref ap) = alt_phit
                                    && !ap.is_empty()
                                    && mid_phit.contig_id() == ap.contig_id()
                                {
                                    // Matched second contig.
                                    let mut ap_clone = ap.clone();
                                    ap_clone.set_resulted_from_open_search(true);
                                    raw_hits.push((alt_iter.pos(), ap_clone));
                                    mid_acceptable = true;
                                }
                            }
                        }
                    }

                    if mid_acceptable {
                        // Advance past the alt position and continue.
                        let mut next_iter = alt_iter;
                        next_iter.advance();
                        iter = next_iter;
                        continue;
                    } else {
                        // Walk safely from backup+2 to the target.
                        iter = backup_iter;
                        iter.advance();
                        iter.advance();
                        Self::walk_safely_until::<K>(
                            index,
                            &mut iter,
                            query,
                            read,
                            next_read_pos,
                            raw_hits,
                        );
                        continue;
                    }
                }

                // skip_dist <= 1: just advance by 1.
                iter.advance();
            } else {
                // Miss: advance by 1.
                iter.advance();
            }
        }
    }

    // -----------------------------------------------------------------------
    // walk_safely_until
    // -----------------------------------------------------------------------

    /// Walk safely one k-mer at a time, querying the index and extending along
    /// contigs via SPSS comparison.
    ///
    /// Matches C++ `walk_safely_until` (lines 548-692).
    fn walk_safely_until<const K: usize>(
        index: &'idx ReferenceIndex<D, C>,
        iter: &mut ReadKmerIter<'_>,
        query: &mut PiscemStreamingQuery<'_, K, D>,
        _read: &[u8],
        end_read_pos: i32,
        raw_hits: &mut Vec<(i32, ProjectedHits<'idx>)>,
    ) where
        Kmer<K>: KmerBits,
    {
        let k = index.k() as i32;

        while !iter.is_exhausted() && iter.pos() <= end_read_pos {
            let kmer_bytes = iter.kmer_bytes();

            // Skip homopolymers.
            if is_homopolymer(kmer_bytes) {
                iter.advance();
                continue;
            }

            // Position tracking in PiscemStreamingQuery auto-detects jumps
            // (e.g., after SPSS-based contig walks) and resets the engine.
            let result = query.lookup_at(kmer_bytes, iter.pos());

            if let Some(phit_info) = index.resolve_lookup(&result) {
                if phit_info.is_empty() {
                    iter.advance();
                    continue;
                }

                let read_pos = iter.pos();
                let initial_search_pos = read_pos;

                let c_start_pos = phit_info.global_pos() as i64 - phit_info.contig_pos() as i64;
                let c_end_pos = c_start_pos + phit_info.contig_len() as i64;
                let mut c_curr_pos = phit_info.global_pos() as i64;

                // Add hit if advancing past previous.
                if raw_hits.is_empty() || read_pos > raw_hits.last().unwrap().0 {
                    let mut proj_hit = phit_info.clone();
                    proj_hit.set_resulted_from_open_search(true);
                    raw_hits.push((read_pos, proj_hit));
                }

                // Compute direction and distance to contig end.
                let direction: i32;
                let mut dist_to_contig_end: i64;
                if phit_info.hit_fw_on_contig() {
                    direction = 1;
                    dist_to_contig_end = c_end_pos - (c_curr_pos + k as i64);
                } else {
                    direction = -1;
                    dist_to_contig_end = phit_info.contig_pos() as i64;
                }

                // Walk along the contig, comparing SPSS k-mers to read k-mers.
                let mut matches = true;
                let mut ended_on_match = false;
                let mut last_valid_hit = raw_hits.last().unwrap().clone();

                // Take the steps whose k-mer matches the contig in the hit's
                // orientation in blocks of k instead of one base at a time:
                // the step-by-step loop below would accept each of them, and
                // ends in the state set here. It then resumes from the first
                // step that differs (a mismatch, a k-mer matching the other
                // way, an invalid base, or the end of the read or contig).
                let max_steps = dist_to_contig_end.min((iter.max_pos - iter.pos) as i64) as i32;
                if max_steps > 0 {
                    let dict = index.dict();
                    let c0 = c_curr_pos;
                    let n = iter.matching_steps(max_steps, direction, |j| {
                        let p = (c0 + (direction * j) as i64) as usize;
                        <Kmer<K> as KmerBits>::to_u64(dict.kmer_at_pos::<K>(p).bits())
                    });
                    if n > 0 {
                        iter.jump_forward(n);
                        let offset = direction * n;
                        dist_to_contig_end -= n as i64;
                        c_curr_pos += offset as i64;
                        // The per-step loop leaves the orientation of the
                        // last step, which `is_equivalent` decides.
                        let ref_kmer: Kmer<K> = dict.kmer_at_pos(c_curr_pos as usize);
                        let ref_bits = <Kmer<K> as KmerBits>::to_u64(ref_kmer.bits());
                        let hit_fw = iter.is_equivalent(ref_bits) == KmerMatchType::IdentityMatch;
                        let phit = &mut last_valid_hit.1;
                        phit.set_resulted_from_open_search(false);
                        phit.set_contig_orientation(hit_fw);
                        phit.set_global_pos((phit.global_pos() as i64 + offset as i64) as u64);
                        phit.set_contig_pos((phit.contig_pos() as i32 + offset) as u32);
                        last_valid_hit.0 = iter.pos();
                        ended_on_match = dist_to_contig_end == 0;
                    }
                }

                while !iter.is_exhausted() && matches && dist_to_contig_end > 0 {
                    let inc_amt = iter.advance();
                    dist_to_contig_end -= inc_amt as i64;

                    if dist_to_contig_end >= 0 {
                        let inc_offset = direction * inc_amt;
                        c_curr_pos += inc_offset as i64;
                        debug_assert!(c_curr_pos >= 0, "cCurrPos must be >= 0");

                        // Read ref k-mer from SPSS and compare to read k-mer.
                        if iter.is_exhausted() {
                            break;
                        }
                        let ref_kmer: Kmer<K> = index.dict().kmer_at_pos(c_curr_pos as usize);
                        let ref_bits = <Kmer<K> as KmerBits>::to_u64(ref_kmer.bits());
                        let match_type = iter.is_equivalent(ref_bits);
                        matches = match_type != KmerMatchType::NoMatch;

                        if matches {
                            let hit_fw = match_type == KmerMatchType::IdentityMatch;
                            let phit = &mut last_valid_hit.1;
                            phit.set_resulted_from_open_search(false);
                            phit.set_contig_orientation(hit_fw);
                            phit.set_global_pos(
                                (phit.global_pos() as i64 + inc_offset as i64) as u64,
                            );
                            phit.set_contig_pos((phit.contig_pos() as i32 + inc_offset) as u32);
                            last_valid_hit.0 = iter.pos();
                            ended_on_match = dist_to_contig_end == 0;
                        } else {
                            break;
                        }
                    } else {
                        // Overshot the end of the contig.
                        break;
                    }
                }

                // If we walked past the initial hit, record the last valid hit.
                if last_valid_hit.0 > raw_hits.last().unwrap().0 {
                    raw_hits.push(last_valid_hit);
                }

                // If we ended on a contig boundary or didn't advance at all,
                // increment to move past.
                if ended_on_match || iter.pos() == initial_search_pos {
                    iter.advance();
                }
            } else {
                // Miss: advance by 1.
                iter.advance();
            }
        }
    }

    // -----------------------------------------------------------------------
    // check_direct_match
    // -----------------------------------------------------------------------

    /// Move forward on the current unitig by the proposed amount and check if
    /// the read k-mer matches the reference k-mer from the SPSS.
    ///
    /// If `add_hit` is true and there is a match with consistent orientation,
    /// the hit is added to `raw_hits`.
    ///
    /// Matches C++ `check_direct_match<add_hit_if_successful>` (lines 699-744).
    ///
    /// **Side effect**: `c_curr_pos` is always modified (+=direction*dist),
    /// regardless of whether the match succeeds.
    #[allow(clippy::too_many_arguments)]
    fn check_direct_match<const K: usize>(
        index: &'idx ReferenceIndex<D, C>,
        iter: &ReadKmerIter<'_>,
        _read: &[u8],
        direction: i32,
        dist: i32,
        c_curr_pos: &mut i64,
        anchor: &ProjectedHits<'idx>,
        raw_hits: &mut Vec<(i32, ProjectedHits<'idx>)>,
        add_hit: bool,
    ) -> bool
    where
        Kmer<K>: KmerBits,
    {
        let inc_offset = direction as i64 * dist as i64;
        *c_curr_pos += inc_offset;

        // Read reference k-mer from SPSS at the new position.
        let ref_kmer: Kmer<K> = index.dict().kmer_at_pos(*c_curr_pos as usize);

        // The projected hit is the *anchor* advanced by `inc_offset` along its
        // contig — NOT `raw_hits.last()`. `dist`/`skip_dist` and `c_curr_pos` are
        // all expressed relative to the anchor, so projecting any other hit (e.g.
        // a prior skip-hit that happens to be `raw_hits.last()` with a larger
        // `contig_pos`) yields a position past the contig end — an out-of-range
        // `contig_pos` for the contig's length (issue #1038). Using the anchor
        // keeps `contig_pos + k <= contig_len`, since `skip_dist` was bounded by
        // the anchor's distance to the contig end.
        let prev_hit_fw = anchor.hit_fw_on_contig();

        // Prepare the projected hit (anchor with offset applied).
        // We'll only use this if add_hit is true and the match succeeds.
        let mut direct_phit = anchor.clone();
        if add_hit {
            direct_phit.set_resulted_from_open_search(false);
            direct_phit.set_global_pos((anchor.global_pos() as i64 + inc_offset) as u64);
            direct_phit.set_contig_pos((anchor.contig_pos() as i32 + inc_offset as i32) as u32);
        }

        // Compare read k-mer to ref k-mer using rolling words (O(1)).
        let ref_bits = <Kmer<K> as KmerBits>::to_u64(ref_kmer.bits());
        let match_type = iter.is_equivalent(ref_bits);
        let matches = match_type != KmerMatchType::NoMatch;

        let hit_fw = match_type == KmerMatchType::IdentityMatch;
        if matches && (hit_fw == prev_hit_fw) {
            if add_hit {
                direct_phit.set_contig_orientation(hit_fw);
                debug_assert!(
                    direct_phit.contig_pos() + index.k() as u32 <= direct_phit.contig_len(),
                    "projected hit escapes contig: contig_pos={} k={} contig_len={}",
                    direct_phit.contig_pos(),
                    index.k(),
                    direct_phit.contig_len()
                );
                raw_hits.push((iter.pos(), direct_phit));
            }
            true
        } else {
            false
        }
    }
}

// ---------------------------------------------------------------------------
// Tests
// ---------------------------------------------------------------------------

#[cfg(test)]
mod tests {
    use super::*;

    // ---- ReadKmerIter tests ----

    /// The derived `rc` (reverse_bits-based) must equal the straightforward
    /// per-base construction for every window, across k and case-mixed bases.
    #[test]
    fn test_build_words_rc_matches_per_base() {
        fn per_base(read: &[u8], start: usize, k: usize) -> (u64, u64) {
            let (mut fw, mut rc) = (0u64, 0u64);
            for i in 0..k {
                fw |= ReadKmerIter::encode(read[start + i]) << (2 * i);
                let comp = ReadKmerIter::complement(ReadKmerIter::encode(read[start + k - 1 - i]));
                rc |= comp << (2 * i);
            }
            (fw, rc)
        }
        let bases = b"ACGTacgt";
        let mut st = 0x1234_5678_9abc_def1u64;
        let mut rng = || {
            st ^= st << 13;
            st ^= st >> 7;
            st ^= st << 17;
            st
        };
        for k in [15usize, 19, 23, 27, 31] {
            for _ in 0..5000 {
                let len = k + (rng() % 6) as usize;
                let read: Vec<u8> = (0..len).map(|_| bases[(rng() % 8) as usize]).collect();
                let mut it = ReadKmerIter::new(&read, k);
                while !it.is_exhausted() {
                    let (fw, rc) = per_base(&read, it.pos() as usize, k);
                    assert_eq!(it.fw_word(), fw, "fw k={k} pos={}", it.pos());
                    assert_eq!(it.rc_word(), rc, "rc k={k} pos={}", it.pos());
                    it.advance();
                }
            }
        }
    }

    /// `matching_steps` (block probes) must agree with stepping one base at a
    /// time and comparing whole windows, in both orientations, with
    /// mismatches, invalid bases and mixed case in the read.
    #[test]
    fn test_matching_steps_matches_per_step() {
        let mut st = 0x9e37_79b9_7f4a_7c15u64;
        let mut rng = || {
            st ^= st << 13;
            st ^= st >> 7;
            st ^= st << 17;
            st
        };
        let word = |s: &[u8], at: usize, k: usize| {
            (0..k).fold(0u64, |w, i| w | ReadKmerIter::encode(s[at + i]) << (2 * i))
        };
        let revcomp = |s: &[u8]| -> Vec<u8> {
            s.iter()
                .rev()
                .map(|&b| match b {
                    b'A' => b'T',
                    b'C' => b'G',
                    b'G' => b'C',
                    _ => b'A',
                })
                .collect()
        };
        for k in [15usize, 19, 23, 31] {
            for case in 0..4000 {
                // Include long walks with errors and invalid bases: rescanning
                // the whole suffix at each restart is costly on these reads.
                let len = k + if case % 250 == 0 {
                    10_000
                } else {
                    (rng() % 120) as usize
                };
                let refseq: Vec<u8> = (0..len).map(|_| b"ACGT"[(rng() % 4) as usize]).collect();
                let direction = if case % 2 == 0 { 1 } else { -1 };
                let mut read = if direction > 0 {
                    refseq.clone()
                } else {
                    revcomp(&refseq)
                };
                // Mutate past the first window, which must match.
                for _ in 0..(rng() % 4) {
                    if len > k {
                        let at = k + rng() as usize % (len - k);
                        read[at] = match rng() % 6 {
                            0 => b'N',
                            1 => read[at].to_ascii_lowercase(),
                            _ => b"ACGT"[(rng() % 4) as usize],
                        };
                    }
                }
                let ref_at = |j: i32| {
                    if direction > 0 {
                        word(&refseq, j as usize, k)
                    } else {
                        word(&refseq, len - k - j as usize, k)
                    }
                };
                let it = ReadKmerIter::new(&read, k);
                assert_eq!(it.pos(), 0);
                let max_steps = (len - k) as i32;
                let expected = |fw: u64| {
                    if direction > 0 {
                        fw
                    } else {
                        ReadKmerIter::reverse_complement_word(fw, k)
                    }
                };
                let mut want = 0;
                while want < max_steps {
                    let p = (want + 1) as usize;
                    if !read[p..p + k].iter().all(|&b| is_valid_base(b))
                        || expected(word(&read, p, k)) != ref_at(want + 1)
                    {
                        break;
                    }
                    want += 1;
                }
                for cap in [max_steps, max_steps / 2, 1.min(max_steps)] {
                    assert_eq!(
                        it.matching_steps(cap, direction, ref_at),
                        want.min(cap),
                        "k={k} dir={direction} cap={cap} read={}",
                        String::from_utf8_lossy(&read)
                    );
                }
            }
        }
    }

    #[test]
    fn test_kmer_iter_all_valid() {
        let read = b"ACGTACGTACGT";
        let iter = ReadKmerIter::new(read, 5);
        assert!(!iter.is_exhausted());
        assert_eq!(iter.pos(), 0);

        // Count all valid positions: 0..=(12-5) = 0..=7
        let mut it = iter;
        let mut positions = Vec::new();
        while !it.is_exhausted() {
            positions.push(it.pos());
            it.advance();
        }
        assert_eq!(positions, vec![0, 1, 2, 3, 4, 5, 6, 7]);
    }

    #[test]
    fn test_kmer_iter_with_n() {
        // "ACGTNACGTACGT" — N at position 4
        let read = b"ACGTNACGTACGT";
        let iter = ReadKmerIter::new(read, 5);
        // First valid window starts at position 5 (past the N).
        assert_eq!(iter.pos(), 5);
        assert!(!iter.is_exhausted());
        assert_eq!(iter.kmer_bytes(), b"ACGTA");
    }

    #[test]
    fn test_kmer_iter_leading_n() {
        let read = b"NNACGTACGT";
        let iter = ReadKmerIter::new(read, 5);
        // N at 0,1 → first valid at 2.
        assert_eq!(iter.pos(), 2);
        assert_eq!(iter.kmer_bytes(), b"ACGTA");
    }

    #[test]
    fn test_kmer_iter_trailing_n() {
        let read = b"ACGTACGTN";
        let iter = ReadKmerIter::new(read, 5);
        assert_eq!(iter.pos(), 0);

        // Walk until exhausted.
        let mut it = iter;
        let mut positions = Vec::new();
        while !it.is_exhausted() {
            positions.push(it.pos());
            it.advance();
        }
        // Valid positions: 0,1,2,3 (window 4 would include the N at index 8).
        assert_eq!(positions, vec![0, 1, 2, 3]);
    }

    #[test]
    fn test_kmer_iter_all_n() {
        let read = b"NNNNN";
        let iter = ReadKmerIter::new(read, 5);
        assert!(iter.is_exhausted());
    }

    #[test]
    fn test_kmer_iter_short_read() {
        let read = b"ACG";
        let iter = ReadKmerIter::new(read, 5);
        assert!(iter.is_exhausted());
    }

    #[test]
    fn test_kmer_iter_exact_k() {
        let read = b"ACGTG";
        let iter = ReadKmerIter::new(read, 5);
        assert!(!iter.is_exhausted());
        assert_eq!(iter.pos(), 0);
        assert_eq!(iter.kmer_bytes(), b"ACGTG");

        let mut it = iter;
        it.advance();
        assert!(it.is_exhausted());
    }

    #[test]
    fn test_kmer_iter_advance_by() {
        let read = b"ACGTACGTACGTACGT"; // 16 bases
        let mut iter = ReadKmerIter::new(read, 5);
        assert_eq!(iter.pos(), 0);

        let dist = iter.advance_by(5);
        assert_eq!(dist, 5);
        assert_eq!(iter.pos(), 5);
        assert_eq!(iter.kmer_bytes(), b"CGTAC");
    }

    #[test]
    fn test_kmer_iter_advance_by_with_n() {
        // 18 bases, N's at positions 8 and 9.
        let read = b"ACGTACGTNNACGTACGT";
        let mut iter = ReadKmerIter::new(read, 5);
        assert_eq!(iter.pos(), 0); // Window [0,4] = "ACGTA" valid

        // advance_by(5) does 5 individual advance() calls (matching C++
        // operator+=(n) semantics):
        //   pos 0→1→2→3→10(skip N)→11
        let dist = iter.advance_by(5);
        assert_eq!(iter.pos(), 11);
        assert_eq!(dist, 11); // jumped from 0 to 11
        assert_eq!(iter.kmer_bytes(), b"CGTAC");
    }

    #[test]
    fn test_kmer_iter_clone_restore() {
        let read = b"ACGTACGTACGT";
        let mut iter = ReadKmerIter::new(read, 5);
        assert_eq!(iter.pos(), 0);

        let backup = iter.clone();
        iter.advance();
        iter.advance();
        assert_eq!(iter.pos(), 2);

        // Restore from backup.
        iter = backup;
        assert_eq!(iter.pos(), 0);
    }

    // ---- Logic tests ----

    #[test]
    fn is_homopolymer_matches_bytewise_definition() {
        let reference = |k: &[u8]| !k.is_empty() && k.iter().all(|&b| b == k[0]);
        for n in 0..40usize {
            for base in *b"ACN" {
                let mut k = vec![base; n];
                assert_eq!(is_homopolymer(&k), reference(&k), "n {n}");
                for j in 0..n {
                    let old = k[j];
                    k[j] = b'T';
                    assert_eq!(is_homopolymer(&k), reference(&k), "n {n} j {j}");
                    k[j] = old;
                }
            }
        }
    }

    #[test]
    fn test_is_homopolymer() {
        assert!(is_homopolymer(b"AAAA"));
        assert!(is_homopolymer(b"CCCC"));
        assert!(is_homopolymer(b"TTTTTTTT"));
        assert!(!is_homopolymer(b"ACGT"));
        assert!(!is_homopolymer(b"AACG"));
        assert!(!is_homopolymer(b""));
    }

    #[test]
    fn test_is_equivalent_identity() {
        let iter = ReadKmerIter::new(b"ACGTG", 5);
        let kmer = Kmer::<5>::from_str("ACGTG").unwrap();
        let bits = <Kmer<5> as KmerBits>::to_u64(kmer.bits());
        assert_eq!(iter.is_equivalent(bits), KmerMatchType::IdentityMatch);
    }

    #[test]
    fn test_is_equivalent_twin() {
        let iter = ReadKmerIter::new(b"ACGTG", 5);
        let kmer = Kmer::<5>::from_str("ACGTG").unwrap();
        let rc = kmer.reverse_complement();
        let rc_bits = <Kmer<5> as KmerBits>::to_u64(rc.bits());
        assert_eq!(iter.is_equivalent(rc_bits), KmerMatchType::TwinMatch);
    }

    #[test]
    fn test_is_equivalent_none() {
        let iter = ReadKmerIter::new(b"ACGTG", 5);
        let kmer2 = Kmer::<5>::from_str("TTTTT").unwrap();
        let bits2 = <Kmer<5> as KmerBits>::to_u64(kmer2.bits());
        assert_eq!(iter.is_equivalent(bits2), KmerMatchType::NoMatch);
    }

    #[test]
    fn test_skip_distance_fw() {
        // FW on contig: dist_to_contig_end = contig_len - (contig_pos + k)
        let contig_len: i64 = 100;
        let contig_pos: i64 = 10;
        let k: i64 = 31;
        let dist = contig_len - (contig_pos + k);
        assert_eq!(dist, 59);
    }

    #[test]
    fn test_skip_distance_rc() {
        // RC on contig: dist_to_contig_end = contig_pos
        let contig_pos: i64 = 10;
        let dist = contig_pos;
        assert_eq!(dist, 10);
    }

    // ---- HitSearcher struct tests ----

    // These tests use a minimal mock. Full integration tests require a real
    // dictionary (deferred to integration test suite).

    #[test]
    fn test_is_valid_base() {
        assert!(is_valid_base(b'A'));
        assert!(is_valid_base(b'C'));
        assert!(is_valid_base(b'G'));
        assert!(is_valid_base(b'T'));
        assert!(is_valid_base(b'a'));
        assert!(is_valid_base(b'c'));
        assert!(is_valid_base(b'g'));
        assert!(is_valid_base(b't'));
        assert!(!is_valid_base(b'N'));
        assert!(!is_valid_base(b'n'));
        assert!(!is_valid_base(b'X'));
        assert!(!is_valid_base(b' '));
    }

    #[test]
    fn test_rolling_kmer_advance() {
        let seq = b"ACGTGTTCAA";
        let mut iter = ReadKmerIter::new(seq, 5);
        assert_eq!(iter.pos(), 0);
        assert!(!iter.is_exhausted());

        // Verify first k-mer matches what Kmer::from_str produces
        let kmer0 = Kmer::<5>::from_str("ACGTG").unwrap();
        let bits0 = <Kmer<5> as KmerBits>::to_u64(kmer0.bits());
        assert_eq!(iter.is_equivalent(bits0), KmerMatchType::IdentityMatch);

        // Advance and check second k-mer
        iter.advance();
        assert_eq!(iter.pos(), 1);
        let kmer1 = Kmer::<5>::from_str("CGTGT").unwrap();
        let bits1 = <Kmer<5> as KmerBits>::to_u64(kmer1.bits());
        assert_eq!(iter.is_equivalent(bits1), KmerMatchType::IdentityMatch);
    }
}
