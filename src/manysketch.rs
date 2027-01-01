/// manysketch: massively parallel sketching of sequence files.
use anyhow::{Result, anyhow};
use rayon::prelude::*;

use camino::Utf8Path as Path;
use needletail::parse_fastx_file;
use std::collections::HashSet;
use std::sync::atomic;
use std::sync::atomic::AtomicUsize;

use crate::utils::buildutils::{BuildCollection, is_protein_moltype};
use crate::utils::{load_fasta_fromfile, zipwriter_handle};

pub fn manysketch(
    filelist: String,
    param_str: String,
    output: String,
    singleton: bool,
    force: bool,
    translate: bool,
) -> Result<()> {
    let (fileinfo, n_fastas) = match load_fasta_fromfile(filelist, force) {
        Ok((file_info, n_fastas)) => (file_info, n_fastas),
        Err(e) => bail!("Could not load fromfile csv. Underlying error: {}", e),
    };

    // if no files to process, exit with error
    if n_fastas == 0 {
        bail!("No files to load, exiting.");
    }

    // if output doesn't end in zip, bail
    if Path::new(&output)
        .extension()
        .map_or(true, |ext| ext != "zip")
    {
        bail!("Output must be a zip file.");
    }

    // set up a multi-producer, single-consumer channel that receives BuildCollection
    let (send, recv) =
        std::sync::mpsc::sync_channel::<Option<BuildCollection>>(rayon::current_num_threads());

    // & spawn a thread that is dedicated to printing to a buffered output
    let thrd = zipwriter_handle(recv, output);

    // params --> buildcollection
    let sig_template_result = BuildCollection::from_param_str(param_str.as_str());
    let sig_templates = match sig_template_result {
        Ok(sig_templates) => sig_templates,
        Err(e) => {
            bail!("Failed to parse params string: {}", e);
        }
    };

    // print sig templates to build
    let _params = sig_templates.summarize_params();

    // with --translate, DNA is translated for protein, dayhoff and hp
    // sketches -- except for rows that also have a protein file, which is
    // used for those sketches instead (otherwise we'd build two protein
    // sketches with the same name).
    let has_protein_file: HashSet<&str> = if translate {
        fileinfo
            .iter()
            .filter(|f| f.input_type == "protein")
            .map(|f| f.name.as_str())
            .collect()
    } else {
        HashSet::new()
    };
    let n_untranslated = fileinfo
        .iter()
        .filter(|f| f.input_type == "dna" && has_protein_file.contains(f.name.as_str()))
        .count();
    if n_untranslated > 0 {
        eprintln!(
            "WARNING: {} row(s) have both DNA and protein input files; not translating DNA for these rows. Their protein files are used for protein, dayhoff and hp sketches instead.",
            n_untranslated
        );
    }

    // without --translate, protein, dayhoff and hp sketches are not built
    // from DNA input; tell the user how to build them.
    let n_protein_templates = sig_templates
        .iter()
        .filter(|(_, rec)| is_protein_moltype(&rec.moltype()))
        .count();
    let n_dna_rows = fileinfo.iter().filter(|f| f.input_type == "dna").count();
    let dna_not_translated = !translate && n_protein_templates > 0 && n_dna_rows > 0;
    let translate_hint = if dna_not_translated {
        " To build protein, dayhoff or hp sketches from DNA input, use --translate."
    } else {
        ""
    };
    if dna_not_translated && n_protein_templates < sig_templates.size() {
        eprintln!(
            "WARNING: not building {} protein/dayhoff/hp sketch type(s) for {} DNA input row(s).{}",
            n_protein_templates, n_dna_rows, translate_hint
        );
    }

    // iterate over filelist_paths
    let processed_fastas = AtomicUsize::new(0);
    let failed_paths = AtomicUsize::new(0);
    let skipped_paths: AtomicUsize = AtomicUsize::new(0);

    // set reporting threshold at every 5% or every 1 fasta, whichever is larger)
    let reporting_threshold = std::cmp::max(n_fastas / 20, 1);

    let send_result = fileinfo
        .par_iter()
        .filter_map(|fastadata| {
            let name = &fastadata.name;
            let filenames = &fastadata.paths;
            let input_moltype = &fastadata.input_type;
            let translate_this = translate && !has_protein_file.contains(name.as_str());
            // keep only the sig templates this input can be added to; for
            // singleton sketching, this filtered set is cloned per record.
            let mut file_templates = sig_templates.clone();
            file_templates.select_for_input(input_moltype, translate_this);
            let mut sigs = file_templates.clone();

            // if no sigs to build, skip this iteration
            if sigs.is_empty() {
                skipped_paths.fetch_add(filenames.len(), atomic::Ordering::SeqCst);
                processed_fastas.fetch_add(1, atomic::Ordering::SeqCst);
                return None;
            }

            for filename in filenames {
                // increment processed_fastas counter; make 1-based for % reporting
                let i = processed_fastas.fetch_add(1, atomic::Ordering::SeqCst);
                // progress report at threshold
                if (i + 1) % reporting_threshold == 0 {
                    let percent_processed = (((i + 1) as f64 / n_fastas as f64) * 100.0).round();
                    eprintln!(
                        "Starting file {}/{} ({}%)",
                        (i + 1),
                        n_fastas,
                        percent_processed
                    );
                }
                if singleton {
                    // Open fasta file reader
                    let mut reader = match parse_fastx_file(filename) {
                        Ok(r) => r,
                        Err(err) => {
                            eprintln!("Error opening file {}: {:?}", filename, err);
                            failed_paths.fetch_add(1, atomic::Ordering::SeqCst);
                            return None;
                        }
                    };

                    while let Some(record_result) = reader.next() {
                        match record_result {
                            Ok(record) => {
                                if let Err(err) = sigs.build_singleton_sigs(
                                    record,
                                    input_moltype,
                                    translate_this,
                                    filename.to_string(),
                                ) {
                                    eprintln!(
                                        "Error building signatures from file: {}, {:?}",
                                        filename, err
                                    );
                                    // do we want to keep track of singleton sigs that fail? if so, how?
                                }
                                // send singleton sigs for writing
                                if let Err(e) = send.send(Some(sigs)) {
                                    eprintln!("Unable to send internal data: {:?}", e);
                                    return None;
                                }
                                sigs = file_templates.clone();
                            }
                            Err(err) => eprintln!("Error while processing record: {:?}", err),
                        }
                    }
                } else {
                    match sigs.build_sigs_from_file_or_stdin(
                        input_moltype,
                        translate_this,
                        name.clone(),
                        filename.to_string(),
                    ) {
                        Ok(_record_count) => {}
                        Err(err) => {
                            eprintln!(
                                "Error building signatures from file: {}, {:?}",
                                filename, err
                            );
                            failed_paths.fetch_add(1, atomic::Ordering::SeqCst);
                        }
                    }
                }
            }
            // if singleton sketches, they have already been written; only send aggregated sketches to be written
            if singleton { None } else { Some(sigs) }
        })
        .try_for_each_with(
            send.clone(),
            |s: &mut std::sync::mpsc::SyncSender<Option<BuildCollection>>, sigs| {
                if let Err(e) = s.send(Some(sigs)) {
                    Err(format!("Unable to send internal data: {:?}", e))
                } else {
                    Ok(())
                }
            },
        );

    // Send None to sigwriter to signal completion + write manifest
    if let Err(e) = send.send(None) {
        eprintln!("Unable to send completion signal: {:?}", e);
    }
    // do some cleanup and error handling -
    if let Err(e) = send_result {
        eprintln!("Error during parallel processing: {}", e);
    }

    // join the writer thread
    if let Err(e) = thrd
        .join()
        .unwrap_or_else(|e| Err(anyhow!("Thread panicked: {:?}", e)))
    {
        eprintln!("Error in sigwriter thread: {:?}", e);
    }

    // done!
    let i: usize = processed_fastas.load(atomic::Ordering::SeqCst);
    eprintln!("DONE. Processed {} fasta files", i);

    let failed_paths = failed_paths.load(atomic::Ordering::SeqCst);

    if failed_paths == i {
        bail!("Could not load fasta files: no signatures created.");
    }
    if failed_paths > 0 {
        eprintln!(
            "WARNING: {} fasta files failed to load. See error messages above.",
            failed_paths
        );
    }

    let skipped_paths = skipped_paths.load(atomic::Ordering::SeqCst);
    if skipped_paths == i {
        bail!(
            "No fasta files compatible with provided sketch parameters: no signatures created.{}",
            translate_hint
        );
    }
    if skipped_paths > 0 {
        eprintln!(
            "WARNING: {} fasta files skipped - no compatible signatures.{}",
            skipped_paths, translate_hint
        );
    }

    Ok(())
}
