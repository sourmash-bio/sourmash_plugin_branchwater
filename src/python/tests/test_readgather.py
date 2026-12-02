"""
Test 'sourmash scripts readgather'

The database is built from 2.fa.gz, 47.fa.gz and 63.fa.gz; queries are reads
from SRR606249 (the Shakya et al. mock community, which contains these genomes).

SRR606249_1.subset.fastq.gz contains 16 N-free reads selected from
SRR606249_1.fastq.gz: 5 from 2.fa, 3 from 47.fa, 5 from 63.fa, and 3 that
share no k-mers with any of the three.

Reads are ~100bp, so the database is sketched at scaled=10 (~7 hashes/read);
at scaled=1000 a single read would almost never have a hash in common with
the database.
"""

import csv
import gzip
import os
import pytest
import pandas

from . import sourmash_tst_utils as utils
from .sourmash_tst_utils import (
    get_test_data,
    index_siglist,
    RunnerContext,
    TempDirectory,
)

READS = "SRR606249_1.subset.fastq.gz"
SCALED = 10

# database sketches are named after their FASTA files
NAME_2 = "2.fa.gz"
NAME_47 = "47.fa.gz"
NAME_63 = "63.fa.gz"

# read accession -> expected (only) gather match
EXPECTED_MATCHES = {
    "SRR606249.760": NAME_2,
    "SRR606249.786": NAME_2,
    "SRR606249.1056": NAME_2,
    "SRR606249.1250": NAME_2,
    "SRR606249.1309": NAME_2,
    "SRR606249.1083": NAME_47,
    "SRR606249.1646": NAME_47,
    "SRR606249.3411": NAME_47,
    "SRR606249.11440": NAME_63,
    "SRR606249.20607": NAME_63,
    "SRR606249.21221": NAME_63,
    "SRR606249.24546": NAME_63,
    "SRR606249.35029": NAME_63,
}
NO_MATCH_READS = {"SRR606249.731", "SRR606249.733", "SRR606249.735"}
N_READS = len(EXPECTED_MATCHES) + len(NO_MATCH_READS)


PROTEIN_MOLTYPES = ("protein", "dayhoff", "hp")


def build_db(runner, fastas, scaled, name, *, ksize=31, moltype="DNA"):
    """
    Sketch FASTA files (one sketch per file, named after the file) and build
    a RocksDB index. DNA and skipmer sketches are built with manysketch;
    protein, dayhoff and hp sketches are built by translating the DNA with
    'sourmash sketch translate'.
    """
    zipfile = runner.output(f"{name}.zip")
    if moltype in PROTEIN_MOLTYPES:
        zips = []
        for i, f in enumerate(fastas):
            out = runner.output(f"{name}.{i}.zip")
            runner.sourmash(
                "sketch",
                "translate",
                "-p",
                f"{moltype},k={ksize},scaled={scaled}",
                get_test_data(f),
                "--name",
                f,
                "-o",
                out,
            )
            zips.append(out)
        runner.sourmash("sig", "cat", *zips, "-o", zipfile)
    else:
        csvfile = runner.output(f"{name}.manysketch.csv")
        with open(csvfile, "w", newline="") as fp:
            w = csv.writer(fp)
            w.writerow(["name", "genome_filename", "protein_filename"])
            for f in fastas:
                w.writerow([f, get_test_data(f), ""])

        runner.sourmash(
            "scripts",
            "manysketch",
            csvfile,
            "-p",
            f"{moltype.lower()},k={ksize},scaled={scaled}",
            "-o",
            zipfile,
        )
    db = runner.output(f"{name}.rocksdb")
    index_siglist(runner, zipfile, db, ksize=ksize, moltype=moltype)
    return db


@pytest.fixture(scope="module")
def db_factory():
    """
    Build RocksDB databases once per module and reuse them across tests;
    sketching 2.fa at scaled=10 and indexing it is the slowest part of
    these tests. readgather opens databases read-only.
    """
    with TempDirectory() as location:
        runner = RunnerContext(location)
        cache = {}

        def get_db(
            fastas=("2.fa.gz", "47.fa.gz", "63.fa.gz"),
            *,
            scaled=SCALED,
            ksize=31,
            moltype="DNA",
        ):
            key = (tuple(fastas), scaled, ksize, moltype)
            if key not in cache:
                name = f"db{len(cache)}"
                cache[key] = build_db(
                    runner, fastas, scaled, name, ksize=ksize, moltype=moltype
                )
            return cache[key]

        yield get_db


@pytest.fixture
def db(db_factory):
    "RocksDB of 2.fa, 47.fa and 63.fa at k=31, scaled=10."
    return db_factory()


def subset_reads(out, accessions):
    "Write the reads with the given accessions from the test subset to 'out'."
    n_written = 0
    with gzip.open(get_test_data(READS), "rt") as fp, open(out, "wt") as outfp:
        for record in zip(*[fp] * 4):
            if record[0][1:].split()[0] in accessions:
                outfp.write("".join(record))
                n_written += 1
    assert n_written == len(accessions)
    return out


def load_results(csvfile):
    "Load gather CSV, adding a 'read' column with the read accession."
    df = pandas.read_csv(csvfile)
    df["read"] = df["query_name"].str.split().str[0]
    return df


def count_data_rows(csvfile):
    "Count non-header rows in a CSV file; an empty file has zero rows."
    with open(csvfile) as fp:
        lines = [line for line in fp if line.strip()]
    return max(len(lines) - 1, 0)


def test_installed(runtmp):
    with pytest.raises(utils.SourmashCommandFailed):
        runtmp.sourmash("scripts", "readgather")

    assert "readgather [-h]" in runtmp.last_result.err


def test_simple(runtmp, db, capfd):
    # each matching read should be assigned to the genome it came from
    query = get_test_data(READS)
    g_output = runtmp.output("out.csv")

    runtmp.sourmash(
        "scripts", "readgather", query, db, "-o", g_output, "-s", str(SCALED)
    )
    assert os.path.exists(g_output)

    df = load_results(g_output)
    assert len(df) == len(EXPECTED_MATCHES)
    assert dict(zip(df["read"], df["match_name"])) == EXPECTED_MATCHES
    assert not NO_MATCH_READS & set(df["read"])

    # one match per read
    assert set(df["gather_result_rank"]) == {0}

    captured = capfd.readouterr()
    assert f"Processed {N_READS} records total" in captured.out
    assert (
        f"Found gather results for {len(EXPECTED_MATCHES)}/{N_READS} records"
        in captured.err
    )


def test_verbose(runtmp, db, capfd):
    # per-record match messages are only printed with -v/--verbose
    query = get_test_data(READS)
    g_output = runtmp.output("out.csv")

    runtmp.sourmash(
        "scripts", "readgather", query, db, "-o", g_output, "-s", str(SCALED)
    )
    captured = capfd.readouterr()
    assert "Matches found for record" not in captured.err

    runtmp.sourmash(
        "scripts", "readgather", query, db, "-o", g_output, "-s", str(SCALED), "-v"
    )
    captured = capfd.readouterr()
    assert captured.err.count("Matches found for record") == len(EXPECTED_MATCHES)
    for read in EXPECTED_MATCHES:
        assert f"Matches found for record: {read} " in captured.err


def test_cache_eviction_same_results(runtmp, db, capfd):
    # a match sketch cache too small to hold even one reference sketch forces
    # evictions and reloads, but must not change the results.
    query = get_test_data(READS)

    default_output = runtmp.output("default.csv")
    runtmp.sourmash(
        "scripts", "readgather", query, db, "-o", default_output, "-s", str(SCALED)
    )
    capfd.readouterr()

    small_output = runtmp.output("small_cache.csv")
    runtmp.sourmash(
        "scripts",
        "readgather",
        query,
        db,
        "-o",
        small_output,
        "-s",
        str(SCALED),
        "--max-cache-memory",
        "0.000001",
    )
    captured = capfd.readouterr()
    assert "Match sketch cache:" in captured.err
    assert " 0 evictions" not in captured.err

    key = ["query_name", "gather_result_rank"]
    default_df = pandas.read_csv(default_output).sort_values(key)
    small_df = pandas.read_csv(small_output).sort_values(key)
    pandas.testing.assert_frame_equal(
        default_df.reset_index(drop=True), small_df.reset_index(drop=True)
    )


def test_simple_output_values(runtmp, db):
    # check output columns for the reads
    query = get_test_data(READS)
    g_output = runtmp.output("out.csv")

    runtmp.sourmash(
        "scripts", "readgather", query, db, "-o", g_output, "-s", str(SCALED)
    )

    df = load_results(g_output)
    assert set(df["query_filename"]) == {query}
    assert set(df["ksize"]) == {31}
    assert set(df["scaled"]) == {SCALED}
    assert set(df["moltype"]) == {"DNA"}
    assert df["query_md5"].nunique() == len(df)

    # every read except SRR606249.1083 is entirely contained in its match
    full = df[df["read"] != "SRR606249.1083"]
    for _, row in full.iterrows():
        assert row["intersect_bp"] == row["query_bp"]
        assert row["f_unique_to_query"] == 1.0
        assert row["f_orig_query"] == 1.0
        assert row["remaining_bp"] == 0
        # reads are tiny compared to the genomes they match
        assert row["f_match"] < 0.01


def test_partially_matching_read(runtmp, db):
    # SRR606249.1083 only partly matches 47.fa
    query = subset_reads(runtmp.output("read.fq"), {"SRR606249.1083"})
    g_output = runtmp.output("out.csv")

    runtmp.sourmash(
        "scripts", "readgather", query, db, "-o", g_output, "-s", str(SCALED)
    )

    df = load_results(g_output)
    assert len(df) == 1
    row = df.iloc[0]
    assert row["match_name"] == NAME_47
    assert row["intersect_bp"] < row["query_bp"]
    assert row["f_unique_to_query"] == pytest.approx(2 / 3, abs=0.01)


def test_nomatch(runtmp, db, capfd):
    # reads that share no k-mers with the database -> no results, but success
    query = subset_reads(runtmp.output("nomatch.fq"), NO_MATCH_READS)
    g_output = runtmp.output("out.csv")

    runtmp.sourmash(
        "scripts", "readgather", query, db, "-o", g_output, "-s", str(SCALED)
    )

    assert os.path.exists(g_output)
    assert count_data_rows(g_output) == 0

    captured = capfd.readouterr()
    assert f"Processed {len(NO_MATCH_READS)} records total" in captured.out
    assert f"Found gather results for 0/{len(NO_MATCH_READS)} records" in captured.err


def test_db_subset(runtmp, db_factory, capfd):
    # with only 2.fa in the database, only reads from 2.fa match
    db = db_factory(["2.fa.gz"])
    query = get_test_data(READS)
    g_output = runtmp.output("out.csv")

    runtmp.sourmash(
        "scripts", "readgather", query, db, "-o", g_output, "-s", str(SCALED)
    )

    df = load_results(g_output)
    expected = {r for r, m in EXPECTED_MATCHES.items() if m == NAME_2}
    assert set(df["read"]) == expected
    assert set(df["match_name"]) == {NAME_2}

    captured = capfd.readouterr()
    assert f"Found gather results for {len(expected)}/{N_READS} records" in captured.err


def test_threshold_hashes(runtmp, db):
    # -t is in hashes; only reads with at least that many matching hashes
    # are reported.
    query = get_test_data(READS)
    g_output = runtmp.output("out.csv")

    runtmp.sourmash(
        "scripts",
        "readgather",
        query,
        db,
        "-o",
        g_output,
        "-s",
        str(SCALED),
        "-t",
        "10",
    )

    df = load_results(g_output)
    # reads with >= 10 hashes (100bp at scaled=10) in common with their match
    assert set(df["read"]) == {"SRR606249.786", "SRR606249.21221", "SRR606249.35029"}
    for _, row in df.iterrows():
        assert row["intersect_bp"] / SCALED >= 10
        assert row["match_name"] == EXPECTED_MATCHES[row["read"]]


def test_threshold_hashes_none_pass(runtmp, db, capfd):
    # a threshold higher than any read's hash count yields no results
    query = get_test_data(READS)
    g_output = runtmp.output("out.csv")

    runtmp.sourmash(
        "scripts",
        "readgather",
        query,
        db,
        "-o",
        g_output,
        "-s",
        str(SCALED),
        "-t",
        "1000",
    )

    assert count_data_rows(g_output) == 0
    captured = capfd.readouterr()
    assert f"Found gather results for 0/{N_READS} records" in captured.err


def test_explicit_higher_scaled(runtmp, db):
    # requesting a scaled higher than the database's downsamples; with fewer
    # hashes per read, some reads may drop out, but any reported match must
    # still be correct.
    query = get_test_data(READS)
    g_output = runtmp.output("out.csv")

    runtmp.sourmash(
        "scripts",
        "readgather",
        query,
        db,
        "-o",
        g_output,
        "-s",
        "20",
        "-t",
        "1",
    )

    df = load_results(g_output)
    assert len(df) > 0
    assert set(df["scaled"]) == {20}
    for _, row in df.iterrows():
        assert row["match_name"] == EXPECTED_MATCHES[row["read"]]


def test_default_scaled_lower_than_db_fails(runtmp, db_factory, capfd):
    # the default --scaled is 1000; a database built at a higher scaled
    # can't be searched at that resolution.
    db = db_factory(scaled=10000)
    query = get_test_data(READS)
    g_output = runtmp.output("out.csv")

    with pytest.raises(utils.SourmashCommandFailed):
        runtmp.sourmash("scripts", "readgather", query, db, "-o", g_output)

    captured = capfd.readouterr()
    assert (
        "database scaled (10000) is higher than requested scaled (1000)" in captured.err
    )


def test_scaled_lower_than_db_fails(runtmp, db, capfd):
    # requesting a scaled lower than the database's is an error
    query = get_test_data(READS)
    g_output = runtmp.output("out.csv")

    with pytest.raises(utils.SourmashCommandFailed):
        runtmp.sourmash("scripts", "readgather", query, db, "-o", g_output, "-s", "1")

    captured = capfd.readouterr()
    assert (
        f"database scaled ({SCALED}) is higher than requested scaled (1)"
        in captured.err
    )


def test_ksize_not_in_db(runtmp, db, capfd):
    # database built at k=31; querying at k=21 is an error
    query = get_test_data(READS)
    g_output = runtmp.output("out.csv")

    with pytest.raises(utils.SourmashCommandFailed):
        runtmp.sourmash(
            "scripts",
            "readgather",
            query,
            db,
            "-o",
            g_output,
            "-s",
            str(SCALED),
            "-k",
            "21",
        )

    captured = capfd.readouterr()
    assert "requested ksize (21) does not match database ksize (31)" in captured.err
    assert not os.path.exists(g_output)


# skipm1n3 keeps 1 base in 3, so a k=21 skipmer spans ~63bp and a ~100bp read
# yields only a handful of hashes at scaled=10; only these 7 reads reach the
# default threshold of 4 hashes. skipm2n3 yields enough hashes for all 13.
SKIPM1N3_MATCHED_READS = {
    "SRR606249.760",
    "SRR606249.1056",
    "SRR606249.1309",
    "SRR606249.1646",
    "SRR606249.20607",
    "SRR606249.21221",
    "SRR606249.24546",
}


@pytest.mark.parametrize(
    "moltype,matched_reads",
    [
        ("skipm1n3", SKIPM1N3_MATCHED_READS),
        ("skipm2n3", set(EXPECTED_MATCHES)),
    ],
)
def test_skipmers(runtmp, db_factory, capfd, moltype, matched_reads):
    # skipmer databases work, and reads are assigned to the right genomes
    db = db_factory(ksize=21, moltype=moltype)
    query = get_test_data(READS)
    g_output = runtmp.output("out.csv")

    runtmp.sourmash(
        "scripts",
        "readgather",
        query,
        db,
        "-o",
        g_output,
        "-s",
        str(SCALED),
        "-k",
        "21",
        "-m",
        moltype,
    )

    df = load_results(g_output)
    expected = {r: EXPECTED_MATCHES[r] for r in matched_reads}
    assert dict(zip(df["read"], df["match_name"])) == expected
    assert set(df["moltype"]) == {moltype}
    assert set(df["ksize"]) == {21}
    assert set(df["scaled"]) == {SCALED}

    captured = capfd.readouterr()
    assert (
        f"Found gather results for {len(matched_reads)}/{N_READS} records"
        in captured.err
    )


def test_skipmer_moltype_mismatch(runtmp, db_factory, capfd):
    # a skipm2n3 database can't be searched as skipm1n3
    db = db_factory(ksize=21, moltype="skipm2n3")
    query = get_test_data(READS)
    g_output = runtmp.output("out.csv")

    with pytest.raises(utils.SourmashCommandFailed):
        runtmp.sourmash(
            "scripts",
            "readgather",
            query,
            db,
            "-o",
            g_output,
            "-s",
            str(SCALED),
            "-k",
            "21",
            "-m",
            "skipm1n3",
        )

    captured = capfd.readouterr()
    assert (
        "requested moltype (skipm1n3) does not match database moltype (skipm2n3)"
        in captured.err
    )


@pytest.mark.parametrize("moltype", ["protein", "dayhoff", "hp"])
def test_moltype_not_in_db(runtmp, db, capfd, moltype):
    # database built with DNA; querying with another moltype is an error
    query = get_test_data(READS)
    g_output = runtmp.output("out.csv")

    with pytest.raises(utils.SourmashCommandFailed):
        runtmp.sourmash(
            "scripts",
            "readgather",
            query,
            db,
            "-o",
            g_output,
            "-s",
            str(SCALED),
            "-m",
            moltype,
        )

    captured = capfd.readouterr()
    assert (
        f"requested moltype ({moltype}) does not match database moltype (DNA)"
        in captured.err
    )
    assert not os.path.exists(g_output)


def test_against_not_rocksdb(runtmp, capfd):
    # a zip file of sketches is not a valid database for readgather
    against = runtmp.output("against.zip")
    runtmp.sourmash(
        "sketch",
        "dna",
        "-p",
        f"k=31,scaled={SCALED}",
        get_test_data("2.fa.gz"),
        "-o",
        against,
    )
    query = get_test_data(READS)
    g_output = runtmp.output("out.csv")

    with pytest.raises(utils.SourmashCommandFailed):
        runtmp.sourmash("scripts", "readgather", query, against, "-o", g_output)

    captured = capfd.readouterr()
    assert "is not a valid RevIndex database" in captured.err


def test_missing_against(runtmp, capfd):
    query = get_test_data(READS)
    g_output = runtmp.output("out.csv")

    with pytest.raises(utils.SourmashCommandFailed):
        runtmp.sourmash(
            "scripts",
            "readgather",
            query,
            runtmp.output("nonexistent.rocksdb"),
            "-o",
            g_output,
        )

    captured = capfd.readouterr()
    assert "is not a valid RevIndex database" in captured.err


def test_missing_query(runtmp, db, capfd):
    g_output = runtmp.output("out.csv")

    with pytest.raises(utils.SourmashCommandFailed):
        runtmp.sourmash(
            "scripts",
            "readgather",
            runtmp.output("no-such.fq.gz"),
            db,
            "-o",
            g_output,
            "-s",
            str(SCALED),
        )

    captured = capfd.readouterr()
    assert "Error opening file" in captured.err


def test_empty_query(runtmp, db, capfd):
    query = runtmp.output("empty.fq")
    open(query, "wt").close()
    g_output = runtmp.output("out.csv")

    with pytest.raises(utils.SourmashCommandFailed):
        runtmp.sourmash(
            "scripts", "readgather", query, db, "-o", g_output, "-s", str(SCALED)
        )

    captured = capfd.readouterr()
    assert "Error opening file" in captured.err


def test_output_required(runtmp, db):
    query = get_test_data(READS)

    with pytest.raises(utils.SourmashCommandFailed):
        runtmp.sourmash("scripts", "readgather", query, db)

    assert "-o/--output-gather" in runtmp.last_result.err


def test_matches_fastmultigather(runtmp, db):
    # readgather on reads should agree with fastmultigather run on
    # per-read sketches, against the same RocksDB. readgather tracks
    # abundance when sketching reads, so sketch the reads with abundance too.
    query = get_test_data(READS)

    query_sigs = runtmp.output("query.zip")
    runtmp.sourmash(
        "sketch",
        "dna",
        "-p",
        f"k=31,scaled={SCALED},abund",
        "--singleton",
        query,
        "-o",
        query_sigs,
    )

    fa_output = runtmp.output("readgather.csv")
    runtmp.sourmash(
        "scripts", "readgather", query, db, "-o", fa_output, "-s", str(SCALED)
    )

    # readgather's default threshold is 4 hashes; fastmultigather's
    # threshold is in bp.
    mg_output = runtmp.output("fastmultigather.csv")
    runtmp.sourmash(
        "scripts",
        "fastmultigather",
        query_sigs,
        db,
        "-o",
        mg_output,
        "-s",
        str(SCALED),
        "-t",
        str(4 * SCALED),
    )

    fa_df = pandas.read_csv(fa_output)
    mg_df = pandas.read_csv(mg_output)

    # same output columns
    assert set(fa_df.columns) == set(mg_df.columns)

    # compare every column
    compare_cols = sorted(fa_df.columns)
    key = ["query_name", "gather_result_rank"]
    fa_cmp = fa_df[compare_cols].sort_values(key).reset_index(drop=True)
    mg_cmp = mg_df[compare_cols].sort_values(key).reset_index(drop=True)

    assert len(fa_cmp) == len(EXPECTED_MATCHES)
    pandas.testing.assert_frame_equal(fa_cmp, mg_cmp, check_dtype=False)


@pytest.mark.parametrize("moltype", PROTEIN_MOLTYPES)
def test_translated_reads_match_fastmultigather(runtmp, db_factory, moltype):
    # DNA reads searched against a protein/dayhoff/hp database are translated;
    # results should agree with translating the reads with 'sourmash sketch
    # translate' and running fastmultigather.
    db = db_factory(["47.fa.gz", "63.fa.gz"], ksize=10, moltype=moltype)
    query = get_test_data(READS)

    rg_output = runtmp.output("readgather.csv")
    runtmp.sourmash(
        "scripts",
        "readgather",
        query,
        db,
        "-o",
        rg_output,
        "-s",
        str(SCALED),
        "-k",
        "10",
        "-m",
        moltype,
    )

    query_sigs = runtmp.output("query.zip")
    runtmp.sourmash(
        "sketch",
        "translate",
        "-p",
        f"{moltype},k=10,scaled={SCALED},abund",
        "--singleton",
        query,
        "-o",
        query_sigs,
    )
    mg_output = runtmp.output("fastmultigather.csv")
    runtmp.sourmash(
        "scripts",
        "fastmultigather",
        query_sigs,
        db,
        "-o",
        mg_output,
        "-s",
        str(SCALED),
        "-k",
        "10",
        "-m",
        moltype,
        "-t",
        str(4 * SCALED),
    )

    rg_df = load_results(rg_output)
    mg_df = pandas.read_csv(mg_output)

    # translated reads from 47 and 63 should be found
    assert len(rg_df) > 0
    assert set(rg_df["match_name"]) <= {NAME_47, NAME_63}
    assert set(rg_df["moltype"]) == {moltype}
    assert set(rg_df["ksize"]) == {10}

    key = ["query_name", "gather_result_rank"]
    compare_cols = sorted(set(mg_df.columns) - {"query_filename"})
    pandas.testing.assert_frame_equal(
        rg_df[compare_cols].sort_values(key).reset_index(drop=True),
        mg_df[compare_cols].sort_values(key).reset_index(drop=True),
        check_dtype=False,
    )


def test_protein_input(runtmp):
    # protein sequence input (-I protein) is sketched with add_protein
    query = get_test_data("short-protein.fa")
    against = runtmp.output("prot.zip")
    runtmp.sourmash(
        "sketch",
        "protein",
        "-p",
        "k=10,scaled=1",
        query,
        "--name",
        "short-protein",
        "-o",
        against,
    )
    db = runtmp.output("prot.rocksdb")
    index_siglist(runtmp, against, db, ksize=10, moltype="protein")

    g_output = runtmp.output("out.csv")
    runtmp.sourmash(
        "scripts",
        "readgather",
        query,
        db,
        "-o",
        g_output,
        "-I",
        "protein",
        "-m",
        "protein",
        "-k",
        "10",
        "-s",
        "1",
    )

    df = pandas.read_csv(g_output)
    assert len(df) == 1
    row = df.iloc[0]
    assert row["match_name"] == "short-protein"
    assert row["f_orig_query"] == 1.0
    assert row["f_match"] == 1.0
    assert row["moltype"] == "protein"
    assert row["ksize"] == 10


def test_protein_input_dna_db_fails(runtmp, db, capfd):
    # protein input can't be searched against a DNA database
    query = get_test_data("short-protein.fa")
    g_output = runtmp.output("out.csv")

    with pytest.raises(utils.SourmashCommandFailed):
        runtmp.sourmash(
            "scripts",
            "readgather",
            query,
            db,
            "-o",
            g_output,
            "-I",
            "protein",
            "-s",
            str(SCALED),
        )

    captured = capfd.readouterr()
    assert (
        "input moltype 'protein' cannot be searched against a DNA database"
        in captured.err
    )
