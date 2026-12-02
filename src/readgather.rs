use anyhow::{Result, bail};
use needletail::parse_fastx_file;
use rayon::prelude::*;
use sourmash::selection::Selection;
// use sourmash::encodings::HashFunctions;
use camino::Utf8PathBuf;
use sourmash::index::revindex::{RevIndex, RevIndexOps};
use sourmash::signature::SigsTrait;
use sourmash::sketch::minhash::{KmerMinHash, KmerMinHashBTree};
use std::sync::atomic::{AtomicUsize, Ordering};

use crate::utils::buildutils::{
    AddSeqMethod, add_seq_method, add_seq_to_sketch, template_minhash_btree,
};
use crate::utils::revindex_gather::{MatchSketchCache, gather_with_cache};
use crate::utils::{
    BranchwaterGatherResult, build_selection, csvwriter_thread, is_revindex_database,
};

// currently just straightforward record --> sketch --> gather using RocksDB
// other ideas/to do:
// - add full-file (lower resolution) prefetch first, to reduce search space
// - add back in-memory gather?
// - write function to filter fasta entries for those with matches (or those without); write to file
// - could use that with this structure for charcoal decontam or other functions

#[allow(clippy::too_many_arguments)]
pub fn readgather(
    query_filename: String,
    index: String,
    input_moltype: String,
    threshold_hashes: u64,
    ksize: u32,
    scaled: u32,
    moltype: String,
    output: String,
    max_cache_bytes: u64,
) -> Result<()> {
    let index_path = Utf8PathBuf::from(index.clone());

    if !is_revindex_database(&index_path) {
        bail!("'{}' is not a valid RevIndex database", index_path);
    }

    // Open database once
    let db = match RevIndex::open(index, true, None) {
        Ok(db) => db,
        Err(e) => {
            return Err(anyhow::anyhow!(
                "cannot open RocksDB database. Error is: {}",
                e
            ));
        }
    };
    println!("Loaded DB");

    let selection = build_selection(ksize as u8, Some(scaled), &moltype);

    // check that the requested moltype and ksize match the database.
    let db_selection = db.collection().selection();

    let db_moltype = db_selection
        .moltype()
        .expect("database selection has no moltype?!");
    let requested_moltype = selection
        .moltype()
        .expect("requested selection has no moltype?!");
    if db_moltype != requested_moltype {
        bail!(
            "requested moltype ({}) does not match database moltype ({})",
            requested_moltype,
            db_moltype
        );
    }

    // decide how query records are sketched; DNA input is translated for
    // protein, dayhoff and hp databases.
    let add_method = add_seq_method(&input_moltype, &requested_moltype, true).ok_or_else(|| {
        anyhow::anyhow!(
            "input moltype '{}' cannot be searched against a {} database",
            input_moltype,
            requested_moltype
        )
    })?;

    let db_ksize = db_selection
        .ksize()
        .expect("database selection has no ksize?!");
    if db_ksize != ksize {
        bail!(
            "requested ksize ({}) does not match database ksize ({})",
            ksize,
            db_ksize
        );
    }

    // grab scaled from the database.
    let (_, max_db_scaled) = db
        .collection()
        .min_max_scaled()
        .expect("no records in db?!");

    let selection_scaled: u32 = match selection.scaled() {
        Some(scaled) => {
            if *max_db_scaled > scaled {
                return Err(anyhow::anyhow!(
                    "Error: database scaled is higher than requested scaled"
                ));
            }
            scaled
        }
        None => {
            eprintln!("Setting scaled={} from the database", *max_db_scaled);
            *max_db_scaled
        }
    };

    let mut set_selection = selection;
    set_selection.set_scaled(selection_scaled);

    let (n_processed, n_failed_records, n_matched_gathers) = fastmultigather_fasta_rocksdb_obj(
        query_filename.as_str(),
        &db,
        &set_selection,
        add_method,
        threshold_hashes,
        output,
        max_cache_bytes,
    )?;

    println!("DONE. Processed {} records total.", n_processed);

    if n_failed_records > 0 {
        eprintln!(
            "WARNING: {} records could not be queried. See error messages above.",
            n_failed_records
        );
    }

    eprintln!(
        "Found gather results for {}/{} records.",
        n_matched_gathers, n_processed,
    );

    Ok(())
}

/// Maximum number of records to read into memory before gathering them in
/// parallel.
const BATCH_MAX_RECORDS: usize = 10_000;
/// Maximum total sequence length (bp) per batch, so that batches of large
/// records (e.g. genomes) don't use too much memory.
const BATCH_MAX_BP: usize = 100_000_000;

/// A sequence record read from the FASTA/FASTQ file.
struct QueryRecord {
    name: String,
    seq: Vec<u8>,
}

/// Outcome of sketching and gathering a single record.
enum RecordOutcome {
    /// Sketched and gathered; contains results (possibly empty).
    Gathered(Vec<BranchwaterGatherResult>),
    /// Could not be sketched.
    SketchFailed,
    /// Sketched, but gather returned an error.
    GatherFailed,
}

pub(crate) fn fastmultigather_fasta_rocksdb_obj(
    query_filename: &str,
    db: &RevIndex,
    selection: &Selection,
    add_method: AddSeqMethod,
    threshold_hashes: u64,
    output: String,
    max_cache_bytes: u64,
) -> Result<(usize, usize, usize)> {
    // Set up a multi-producer, single-consumer channel.
    let (send, recv) =
        std::sync::mpsc::sync_channel::<BranchwaterGatherResult>(rayon::current_num_threads());

    // Spawn a thread for writing CSV output.
    let thrd = csvwriter_thread(recv, Some(output));

    // Atomic counters for tracking progress and failures.
    let processed_records = AtomicUsize::new(0);
    let failed_records = AtomicUsize::new(0);
    let matched_gathers = AtomicUsize::new(0);

    // Extract and validate the required fields from `Selection` using `expect`.
    let ksize = selection.ksize().expect("ksize is not set in selection");
    let scaled = selection.scaled().expect("scaled is not set in selection");
    let hash_function = selection
        .moltype()
        .expect("moltype is not set in selection");

    // Build the minhash template (tracking abundance unless told otherwise).
    let mh_template = template_minhash_btree(
        ksize,
        scaled,
        hash_function,
        selection.abund().unwrap_or(true),
    );

    // Match sketches, loaded on first use and shared across threads.
    let match_cache = MatchSketchCache::new(db, scaled, max_cache_bytes);

    // Open the FASTA/FASTQ file reader.
    let mut reader = parse_fastx_file(query_filename)
        .map_err(|err| anyhow::anyhow!("Error opening file {}: {:?}", query_filename, err))?;

    // Gather one batch of records in parallel, sending results to the writer.
    let process_batch = |batch: &[QueryRecord]| {
        batch
            .par_iter()
            .for_each_with(send.clone(), |send, record| {
                match gather_record(
                    record,
                    query_filename,
                    db,
                    &match_cache,
                    selection,
                    &mh_template,
                    add_method,
                    threshold_hashes,
                ) {
                    RecordOutcome::Gathered(results) => {
                        processed_records.fetch_add(1, Ordering::SeqCst);
                        if !results.is_empty() {
                            eprintln!("Matches found for record: {}", record.name);
                            matched_gathers.fetch_add(1, Ordering::SeqCst);
                            for result in results {
                                if let Err(err) = send.send(result) {
                                    eprintln!("Error sending result: {:?}", err);
                                }
                            }
                        }
                    }
                    RecordOutcome::GatherFailed => {
                        processed_records.fetch_add(1, Ordering::SeqCst);
                    }
                    RecordOutcome::SketchFailed => {
                        failed_records.fetch_add(1, Ordering::SeqCst);
                    }
                }
            });
    };

    // Main loop: read records serially into batches, then gather each batch
    // in parallel.
    let mut batch: Vec<QueryRecord> = Vec::with_capacity(BATCH_MAX_RECORDS);
    let mut batch_bp: usize = 0;
    while let Some(record_result) = reader.next() {
        match record_result {
            Ok(record) => {
                let name = std::str::from_utf8(record.id())
                    .expect("record.id() contains invalid UTF-8")
                    .to_string();
                let seq = record.seq().into_owned();
                batch_bp += seq.len();
                batch.push(QueryRecord { name, seq });

                if batch.len() >= BATCH_MAX_RECORDS || batch_bp >= BATCH_MAX_BP {
                    process_batch(&batch);
                    batch.clear();
                    batch_bp = 0;
                }
            }
            Err(err) => {
                eprintln!("Error processing record in {}: {:?}", query_filename, err);
                failed_records.fetch_add(1, Ordering::SeqCst);
            }
        }
    }
    if !batch.is_empty() {
        process_batch(&batch);
    }

    // Cleanup and join the writer thread.
    drop(send); // Close the sender to signal the thread to finish.
    thrd.join().expect("Unable to join CSV writer thread.");

    let cache_stats = match_cache.stats();
    eprintln!(
        "Match sketch cache: {} hits, {} loads, {} evictions; {} sketches ({:.1} MB) cached at end.",
        cache_stats.hits,
        cache_stats.misses,
        cache_stats.evictions,
        cache_stats.entries,
        cache_stats.bytes as f64 / 1e6,
    );

    // Gather final stats.
    let n_processed = processed_records.load(Ordering::SeqCst);
    let n_failed_records = failed_records.load(Ordering::SeqCst);
    let n_matched_gathers = matched_gathers.load(Ordering::SeqCst);

    if n_processed == 0 {
        Err(anyhow::anyhow!(
            "No records were processed from the FASTA file."
        ))
    } else {
        Ok((n_processed, n_failed_records, n_matched_gathers))
    }
}

/// Sketch a single record and gather it against the database.
#[allow(clippy::too_many_arguments)]
fn gather_record(
    record: &QueryRecord,
    query_filename: &str,
    db: &RevIndex,
    match_cache: &MatchSketchCache,
    selection: &Selection,
    mh_template: &KmerMinHashBTree,
    add_method: AddSeqMethod,
    threshold_hashes: u64,
) -> RecordOutcome {
    let query_name = &record.name;

    // Clone the template minhash for this record.
    let mut build_mh = mh_template.clone();
    if let Err(err) = add_seq_to_sketch(&mut build_mh, &record.seq, add_method) {
        eprintln!(
            "Error building minhash for record '{}' in {}: {:?}",
            query_name, query_filename, err
        );
        return RecordOutcome::SketchFailed;
    }
    let query_mh = KmerMinHash::from(build_mh);
    let query_md5 = query_mh.md5sum();
    let n_unique_kmers = query_mh.n_unique_kmers();

    // Perform the gather operation, with cached match sketches.
    let matches = match gather_with_cache(db, match_cache, &query_mh, threshold_hashes as usize) {
        Ok(matches) => matches,
        Err(err) => {
            eprintln!(
                "Error gathering matches for query '{}': {:?}",
                query_name, err
            );
            return RecordOutcome::GatherFailed;
        }
    };

    let results = matches
        .into_iter()
        .map(|match_| BranchwaterGatherResult {
            intersect_bp: match_.intersect_bp(),
            f_orig_query: match_.f_orig_query(),
            f_match: match_.f_match(),
            f_unique_to_query: match_.f_unique_to_query(),
            f_unique_weighted: match_.f_unique_weighted(),
            average_abund: match_.average_abund(),
            median_abund: match_.median_abund(),
            std_abund: match_.std_abund(),
            match_filename: match_.filename().clone(),
            match_name: match_.name().clone(),
            match_md5: match_.md5().clone(),
            f_match_orig: match_.f_match_orig(),
            unique_intersect_bp: match_.unique_intersect_bp(),
            gather_result_rank: match_.gather_result_rank(),
            remaining_bp: match_.remaining_bp(),
            query_filename: query_filename.to_string(),
            query_name: query_name.clone(),
            query_md5: query_md5.clone(),
            query_bp: n_unique_kmers,
            ksize: selection.ksize().expect("ksize not set!?") as u16,
            moltype: query_mh.hash_function().to_string(),
            scaled: query_mh.scaled(),
            query_n_hashes: query_mh.size() as u64,
            query_abundance: query_mh.track_abundance(),
            query_containment_ani: match_.query_containment_ani(),
            match_containment_ani: match_.match_containment_ani(),
            average_containment_ani: match_.average_containment_ani(),
            max_containment_ani: match_.max_containment_ani(),
            n_unique_weighted_found: match_.n_unique_weighted_found(),
            sum_weighted_found: match_.sum_weighted_found(),
            total_weighted_hashes: match_.total_weighted_hashes(),
            query_containment_ani_ci_low: match_.query_containment_ani_ci_low(),
            query_containment_ani_ci_high: match_.query_containment_ani_ci_high(),
            match_containment_ani_ci_low: match_.match_containment_ani_ci_low(),
            match_containment_ani_ci_high: match_.match_containment_ani_ci_high(),
        })
        .collect();

    RecordOutcome::Gathered(results)
}
