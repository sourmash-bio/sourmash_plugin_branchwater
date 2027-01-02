//! Gather against a RocksDB `RevIndex`, with cached match sketches and
//! gather statistics computed in the plugin.
//!
//! `sourmash`'s `DiskRevIndex::gather` (as of sourmash 0.22) loads each
//! match's signature from storage every time it is found, and
//! `calculate_gather_stats` copies, downsamples and merges the full match
//! sketch. That cost is proportional to the size of the *match*, so when
//! gathering many small queries (e.g. reads) against large references it
//! dominates the run time.
//!
//! This module provides:
//! - [`MatchSketchCache`]: a thread-safe, memory-bounded LRU cache of match
//!   sketches, downsampled once to the gather scaled;
//! - [`calculate_gather_stats_cached`]: the same statistics as sourmash's
//!   `calculate_gather_stats`, using hash lookups instead of full merges when
//!   the query is much smaller than the match;
//! - [`gather_with_cache`]: the gather loop from `DiskRevIndex::gather`,
//!   using the two above.
//!
//! Results are returned as sourmash [`GatherResult`]s so that callers can
//! reuse existing result-handling code. Note that the `match_` signature in
//! these results contains the match name and filename but no sketch data.

use anyhow::{Result, bail};
use sourmash::ani_utils::ani_from_containment;
use sourmash::encodings::HashFunctions;
use sourmash::encodings::Idx;
use sourmash::index::GatherResult;
use sourmash::index::revindex::{CounterGather, RevIndex, RevIndexOps};
use sourmash::signature::SigsTrait;
use sourmash::sketch::minhash::{KmerMinHash, KmerMinHashBTree, max_hash_for_scaled};
use sourmash::storage::SigStore;
use stats::{median, stddev};
use std::collections::HashMap;
use std::sync::atomic::{AtomicU64, Ordering};
use std::sync::{Arc, Mutex};

/// A match sketch held in the cache: its sorted hashes (downsampled to the
/// cache's scaled), sketch parameters, and the metadata needed for results.
///
/// Match abundances are not kept; gather abundance statistics come from the
/// query.
pub struct CachedMatch {
    pub name: String,
    pub filename: String,
    pub md5: String,
    /// Sorted hashes of the match sketch, at `scaled`.
    pub hashes: Vec<u64>,
    pub scaled: u32,
    pub ksize: usize,
    pub hash_function: HashFunctions,
    pub seed: u64,
}

impl CachedMatch {
    /// Build from a match sketch, downsampled to `scaled`.
    pub fn from_minhash(
        mh: &KmerMinHash,
        scaled: u32,
        name: String,
        filename: String,
        md5: String,
    ) -> Result<Self> {
        if mh.scaled() > scaled {
            bail!(
                "match sketch scaled ({}) is higher than gather scaled ({})",
                mh.scaled(),
                scaled
            );
        }
        let max_hash = max_hash_for_scaled(scaled);
        let hashes: Vec<u64> = mh
            .iter_mins()
            .copied()
            .filter(|&h| max_hash == 0 || h <= max_hash)
            .collect();
        Ok(Self {
            name,
            filename,
            md5,
            hashes,
            scaled,
            ksize: mh.ksize(),
            hash_function: mh.hash_function(),
            seed: mh.seed(),
        })
    }

    /// Approximate memory used by this entry, in bytes.
    pub fn memory_bytes(&self) -> u64 {
        (self.hashes.len() * std::mem::size_of::<u64>()
            + self.name.len()
            + self.filename.len()
            + self.md5.len()
            + std::mem::size_of::<Self>()) as u64
    }

    /// Check that a query sketch can be compared to this match.
    fn check_compatible(&self, query: &KmerMinHash) -> Result<()> {
        if query.ksize() != self.ksize
            || query.hash_function() != self.hash_function
            || query.seed() != self.seed
            || query.scaled() != self.scaled
        {
            bail!(
                "query sketch (k={}, {}, seed={}, scaled={}) is not compatible with match '{}' (k={}, {}, seed={}, scaled={})",
                query.ksize(),
                query.hash_function(),
                query.seed(),
                query.scaled(),
                self.name,
                self.ksize,
                self.hash_function,
                self.seed,
                self.scaled
            );
        }
        Ok(())
    }

    /// A lightweight `SigStore` (name and filename only, no sketch data),
    /// used to populate `GatherResult::match_`.
    fn sigstore_stub(&self) -> SigStore {
        SigStore::builder()
            .filename(self.filename.clone())
            .name(self.name.clone())
            .metadata("")
            .storage(None)
            .build()
    }
}

struct CacheEntry {
    entry: Arc<CachedMatch>,
    bytes: u64,
    last_used: u64,
}

#[derive(Default)]
struct CacheState {
    entries: HashMap<Idx, CacheEntry>,
    total_bytes: u64,
    clock: u64,
}

/// Counts of cache activity, for reporting.
#[derive(Debug, Clone, Copy, Default)]
pub struct CacheStats {
    pub hits: u64,
    pub misses: u64,
    pub evictions: u64,
    pub bytes: u64,
    pub entries: usize,
}

/// A thread-safe, memory-bounded cache of match sketches from a `RevIndex`.
///
/// Sketches are loaded on first use and downsampled to `scaled`. When the
/// total size of cached sketches exceeds `max_bytes`, the least recently used
/// sketches are evicted. A single sketch larger than `max_bytes` is still
/// returned, but is evicted as soon as another sketch is loaded.
pub struct MatchSketchCache<'a> {
    db: &'a RevIndex,
    scaled: u32,
    max_bytes: u64,
    state: Mutex<CacheState>,
    hits: AtomicU64,
    misses: AtomicU64,
    evictions: AtomicU64,
}

impl<'a> MatchSketchCache<'a> {
    pub fn new(db: &'a RevIndex, scaled: u32, max_bytes: u64) -> Self {
        Self {
            db,
            scaled,
            max_bytes,
            state: Mutex::new(CacheState::default()),
            hits: AtomicU64::new(0),
            misses: AtomicU64::new(0),
            evictions: AtomicU64::new(0),
        }
    }

    /// The scaled that cached sketches are downsampled to.
    pub fn scaled(&self) -> u32 {
        self.scaled
    }

    /// Get the match sketch for `dataset_id`, loading it if necessary.
    pub fn get(&self, dataset_id: Idx) -> Result<Arc<CachedMatch>> {
        {
            let mut state = self.state.lock().unwrap();
            state.clock += 1;
            let now = state.clock;
            if let Some(e) = state.entries.get_mut(&dataset_id) {
                e.last_used = now;
                self.hits.fetch_add(1, Ordering::Relaxed);
                return Ok(e.entry.clone());
            }
        }

        // Load and downsample outside the lock. If two threads race to load
        // the same sketch, the first one inserted is kept.
        self.misses.fetch_add(1, Ordering::Relaxed);
        let loaded = Arc::new(self.load(dataset_id)?);
        let bytes = loaded.memory_bytes();

        let mut state = self.state.lock().unwrap();
        state.clock += 1;
        let now = state.clock;
        if let Some(e) = state.entries.get_mut(&dataset_id) {
            e.last_used = now;
            return Ok(e.entry.clone());
        }
        state.entries.insert(
            dataset_id,
            CacheEntry {
                entry: loaded.clone(),
                bytes,
                last_used: now,
            },
        );
        state.total_bytes += bytes;
        self.evict_to_limit(&mut state, dataset_id);
        Ok(loaded)
    }

    /// Evict least recently used entries (other than `keep`) until the cache
    /// is within `max_bytes`.
    fn evict_to_limit(&self, state: &mut CacheState, keep: Idx) {
        while state.total_bytes > self.max_bytes && state.entries.len() > 1 {
            let lru = state
                .entries
                .iter()
                .filter(|(id, _)| **id != keep)
                .min_by_key(|(_, e)| e.last_used)
                .map(|(id, _)| *id);
            let Some(lru) = lru else { break };
            if let Some(e) = state.entries.remove(&lru) {
                state.total_bytes -= e.bytes;
                self.evictions.fetch_add(1, Ordering::Relaxed);
            }
        }
    }

    fn load(&self, dataset_id: Idx) -> Result<CachedMatch> {
        let sig = self.db.collection().sig_for_dataset(dataset_id)?;
        let mh = sig
            .minhash()
            .ok_or_else(|| anyhow::anyhow!("no sketch for dataset {}", dataset_id))?;
        CachedMatch::from_minhash(mh, self.scaled, sig.name(), sig.filename(), sig.md5sum())
    }

    /// Current cache statistics.
    pub fn stats(&self) -> CacheStats {
        let state = self.state.lock().unwrap();
        CacheStats {
            hits: self.hits.load(Ordering::Relaxed),
            misses: self.misses.load(Ordering::Relaxed),
            evictions: self.evictions.load(Ordering::Relaxed),
            bytes: state.total_bytes,
            entries: state.entries.len(),
        }
    }
}

/// Returns true if looking up each of `n_small` hashes in a sorted list of
/// `n_large` hashes is expected to be cheaper than merging the two lists.
fn use_lookup(n_small: usize, n_large: usize) -> bool {
    let log2_large = (usize::BITS - n_large.leading_zeros()) as usize;
    n_small.saturating_mul(log2_large.max(1)) < n_small + n_large
}

/// Sorted intersection of two sorted hash lists, returning indices into `a`
/// of the shared hashes.
fn intersect_indices(a: &[u64], b: &[u64]) -> Vec<usize> {
    let mut out = vec![];
    if use_lookup(a.len(), b.len()) {
        for (i, h) in a.iter().enumerate() {
            if b.binary_search(h).is_ok() {
                out.push(i);
            }
        }
    } else if use_lookup(b.len(), a.len()) {
        for h in b {
            if let Ok(i) = a.binary_search(h) {
                out.push(i);
            }
        }
    } else {
        let (mut i, mut j) = (0, 0);
        while i < a.len() && j < b.len() {
            match a[i].cmp(&b[j]) {
                std::cmp::Ordering::Less => i += 1,
                std::cmp::Ordering::Greater => j += 1,
                std::cmp::Ordering::Equal => {
                    out.push(i);
                    i += 1;
                    j += 1;
                }
            }
        }
    }
    out
}

/// Number of hashes shared by two sorted hash lists.
fn intersection_count(a: &[u64], b: &[u64]) -> u64 {
    let (small, large) = if a.len() <= b.len() { (a, b) } else { (b, a) };
    intersect_indices(small, large).len() as u64
}

/// Calculate gather statistics for one match.
///
/// Computes the same values as sourmash's `calculate_gather_stats` (without
/// ANI confidence intervals), but without copying the match sketch, and using
/// hash lookups when the query is much smaller than the match.
///
/// Both query sketches must be at `match_.scaled`. Returns the
/// result and the hashes shared by the match and `remaining_query`.
#[allow(clippy::too_many_arguments)]
pub fn calculate_gather_stats_cached(
    orig_query: &KmerMinHash,
    remaining_query: &KmerMinHash,
    match_: &CachedMatch,
    match_size: usize,
    gather_result_rank: u32,
    sum_weighted_found: u64,
    total_weighted_hashes: u64,
    calc_abund_stats: bool,
) -> Result<(GatherResult, Vec<u64>)> {
    match_.check_compatible(remaining_query)?;
    match_.check_compatible(orig_query)?;

    let match_mins = &match_.hashes;
    let match_n_hashes = match_mins.len();
    let remaining_mins = remaining_query.mins();

    // intersection with the remaining (subtracted) query, in hash order
    let isect_idx = intersect_indices(&remaining_mins, match_mins);
    let isect: Vec<u64> = isect_idx.iter().map(|&i| remaining_mins[i]).collect();
    let isect_size = isect.len();

    // bp remaining in subtracted query
    let remaining_bp =
        (remaining_query.size() - isect_size) as u64 * remaining_query.scaled() as u64;

    // stats for this match vs original query
    let intersect_orig = intersection_count(&orig_query.mins(), match_mins);
    let intersect_bp = match_.scaled as u64 * intersect_orig;
    let f_orig_query = intersect_orig as f64 / orig_query.size() as f64;
    let f_match_orig = intersect_orig as f64 / match_n_hashes as f64;

    // stats for this match vs current (subtracted) query
    let f_match = match_size as f64 / match_n_hashes as f64;
    let unique_intersect_bp = match_.scaled as u64 * isect_size as u64;
    let f_unique_to_query = isect_size as f64 / orig_query.size() as f64;

    // ANI values
    let ksize = match_.ksize as f64;
    let query_containment_ani = ani_from_containment(f_orig_query, ksize);
    let match_containment_ani = ani_from_containment(f_match_orig, ksize);
    let average_containment_ani = (query_containment_ani + match_containment_ani) / 2.0;
    let max_containment_ani = f64::max(query_containment_ani, match_containment_ani);

    // non-abundance weighted defaults
    let mut f_unique_weighted = f_unique_to_query;
    let mut average_abund = 1.0;
    let mut median_abund = 1.0;
    let mut std_abund = 0.0;
    let mut n_unique_weighted_found = 0;
    let mut sum_total_weighted_found = 0;

    // abundance-weighted values, using abundances from the remaining query
    if calc_abund_stats {
        let Some(query_abunds) = remaining_query.abunds() else {
            bail!("query sketch does not track abundance");
        };
        let abunds: Vec<u64> = isect_idx.iter().map(|&i| query_abunds[i]).collect();
        n_unique_weighted_found = abunds.iter().sum();
        sum_total_weighted_found = sum_weighted_found + n_unique_weighted_found;
        f_unique_weighted = n_unique_weighted_found as f64 / total_weighted_hashes as f64;
        average_abund = n_unique_weighted_found as f64 / abunds.len() as f64;
        median_abund = median(abunds.iter().cloned()).unwrap();
        std_abund = stddev(abunds.iter().cloned());
    }

    let result = GatherResult::builder()
        .intersect_bp(intersect_bp)
        .f_orig_query(f_orig_query)
        .f_match(f_match)
        .f_unique_to_query(f_unique_to_query)
        .f_unique_weighted(f_unique_weighted)
        .average_abund(average_abund)
        .median_abund(median_abund)
        .std_abund(std_abund)
        .filename(match_.filename.clone())
        .name(match_.name.clone())
        .md5(match_.md5.clone())
        .match_(match_.sigstore_stub())
        .f_match_orig(f_match_orig)
        .unique_intersect_bp(unique_intersect_bp)
        .gather_result_rank(gather_result_rank)
        .remaining_bp(remaining_bp)
        .n_unique_weighted_found(n_unique_weighted_found)
        .query_containment_ani(query_containment_ani)
        .query_containment_ani_ci_low(None)
        .query_containment_ani_ci_high(None)
        .match_containment_ani_ci_low(None)
        .match_containment_ani_ci_high(None)
        .match_containment_ani(match_containment_ani)
        .average_containment_ani(average_containment_ani)
        .max_containment_ani(max_containment_ani)
        .sum_weighted_found(sum_total_weighted_found)
        .total_weighted_hashes(total_weighted_hashes)
        .build();
    Ok((result, isect))
}

/// Gather `orig_query` against `db`, using `cache` for match sketches.
///
/// Follows the gather loop in sourmash's `DiskRevIndex::gather`, with
/// [`calculate_gather_stats_cached`] for statistics. The query must be at the
/// cache's scaled.
pub fn gather_with_cache(
    db: &RevIndex,
    cache: &MatchSketchCache,
    orig_query: &KmerMinHash,
    threshold: usize,
) -> Result<Vec<GatherResult>> {
    if orig_query.scaled() != cache.scaled() {
        bail!(
            "query scaled ({}) does not match cache scaled ({})",
            orig_query.scaled(),
            cache.scaled()
        );
    }

    let mut cg: CounterGather = db.prepare_gather_counters(orig_query, None)?;
    let mut matches = vec![];
    let mut query = KmerMinHashBTree::from(orig_query.clone());
    let mut sum_weighted_found = 0;
    let total_weighted_hashes = orig_query.sum_abunds();
    let calc_abund_stats = orig_query.track_abundance();

    while !cg.is_empty() {
        let Some((dataset_id, match_size)) = cg.peek(threshold) else {
            break;
        };
        let match_ = cache.get(dataset_id)?;
        let remaining_query = KmerMinHash::from(query.clone());

        let (result, isect) = calculate_gather_stats_cached(
            orig_query,
            &remaining_query,
            &match_,
            match_size,
            matches.len() as u32,
            sum_weighted_found,
            total_weighted_hashes,
            calc_abund_stats,
        )?;
        sum_weighted_found = result.sum_weighted_found();
        matches.push(result);

        // remove matched hashes from the query and from the counters
        let mut isect_mh = KmerMinHash::new(
            cache.scaled(),
            orig_query.ksize() as u32,
            orig_query.hash_function(),
            orig_query.seed(),
            false,
            0,
        );
        isect_mh.add_many(&isect)?;
        query.remove_many(isect.iter().copied())?;
        cg.consume(&isect_mh);
    }
    Ok(matches)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_intersect_indices_strategies_agree() {
        let a: Vec<u64> = (0..50).map(|x| x * 3).collect();
        let b: Vec<u64> = (0..100_000).map(|x| x * 2).collect();
        let small: Vec<u64> = vec![6, 7, 12, 99, 120];

        // merge vs lookup, in both directions
        let expected: Vec<usize> = a
            .iter()
            .enumerate()
            .filter(|(_, h)| b.contains(h))
            .map(|(i, _)| i)
            .collect();
        assert_eq!(intersect_indices(&a, &b), expected);
        assert_eq!(
            intersect_indices(&b, &small)
                .iter()
                .map(|&i| b[i])
                .collect::<Vec<_>>(),
            vec![6, 12, 120]
        );
        assert_eq!(intersect_indices(&small, &b), vec![0, 2, 4]);
        assert_eq!(intersection_count(&small, &b), 3);
        assert_eq!(intersection_count(&b, &small), 3);
    }

    #[test]
    fn test_use_lookup() {
        assert!(use_lookup(7, 270_000));
        assert!(!use_lookup(270_000, 270_000));
    }
}
