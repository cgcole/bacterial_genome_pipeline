#!/usr/bin/env python

import pandas as pd
import numpy as np
import os
import re
import sys
import shutil
import argparse
import subprocess
import tempfile

__copyright__ = ""
__license__ = ""
__version__ = ""
__authors__ = ["cgcole"]
__requires__ = [""]
__provides__ = [""]
__description__ = "This program generates the sample file that will be used to run the snakemake assembly program."

# Long-read type columns added to the hybrid and long sample tables
#   ncbi_platform, ncbi_model  NCBI's Platform and Model for the long-read run; information only,
#                              nothing in this script or the pipeline uses them
#   long_read_type             ont_r9, ont_r10, pacbio_clr or pacbio_hifi, worked out from the reads;
#                              left empty when the detection is ambiguous, so it has to be filled in by hand
#   detected_read_type         detect_long_read_type.py's call, including its best guess when ambiguous
#   read_type_confidence       confident or ambiguous
#   read_vs_read_identity      median read-vs-read identity measured on the sampled reads
#   read_type_notes            why a call is ambiguous, or why detection failed
# A long_read_type that is already filled in (by an earlier run, or by hand) is never re-detected.
READ_TYPE_COLUMNS = [
    "ncbi_platform",
    "ncbi_model",
    "long_read_type",
    "detected_read_type",
    "read_type_confidence",
    "read_vs_read_identity",
    "read_type_notes",
]
# Per-run detection reports and logs (relative to where the script is run, i.e. the repo root)
READ_TYPE_DIR = "logs/read_type_detection"
# detect_long_read_type.py is expected in the same folder as this script (scripts/)
DETECT_SCRIPT = os.path.join(
    os.path.dirname(os.path.abspath(__file__)), "detect_long_read_type.py"
)


def fetch_bioproject_metadata(bioproject):
    os.makedirs("bioproject_metadata", exist_ok=True)
    output_path = f"bioproject_metadata/{bioproject}_SraRunInfo.csv"

    esearch = subprocess.run(
        ["esearch", "-db", "sra", "-query", bioproject], capture_output=True, text=True
    )

    with open(output_path, "w") as f:
        subprocess.run(
            ["efetch", "-format", "runinfo"], input=esearch.stdout, stdout=f, text=True
        )

    # efetch can lose records without failing, and a download with runs missing puts samples in the
    # wrong sample table. So stop, before any table is changed, unless every experiment esearch found
    # is in the download.
    count = re.search(r"<Count>(\d+)</Count>", esearch.stdout)
    if count is None:
        sys.exit(f"Error: esearch failed for {bioproject}; no sample table was changed")
    try:
        metadata = pd.read_csv(output_path)
    except pd.errors.EmptyDataError:
        metadata = pd.DataFrame(columns=["Experiment"])
    expected, found = int(count.group(1)), metadata["Experiment"].nunique()
    if found < expected:
        sys.exit(
            f"Error: the runinfo download for {bioproject} has {found} of the {expected} experiments "
            f"esearch found; no sample table was changed. Run the script again."
        )

    return metadata


def detect_read_type(run, sample, library_id, args):
    """
    Runs detect_long_read_type.py on the start of a long-read run and returns its report as a dict
    (None if the reads couldn't be fetched). Reads come from args.reads_dir if the run's FASTQ is
    there, otherwise the first args.spots reads are streamed with fastq-dump -X. Each report is
    kept in logs/read_type_detection/, so a run is only downloaded and checked once.
    """
    os.makedirs(READ_TYPE_DIR, exist_ok=True)
    report = os.path.join(READ_TYPE_DIR, f"{run}_read_type.tsv")
    log = os.path.join(READ_TYPE_DIR, f"{run}_read_type.log")

    if not os.path.exists(report):
        tmp_dir = tempfile.mkdtemp(prefix=f"{run}_")
        try:
            local = (
                os.path.join(args.reads_dir, f"{run}.fastq.gz")
                if args.reads_dir
                else None
            )
            if local and os.path.exists(local):
                reads = local
                print(f"  {sample} ({run}): checking reads in {local}")
            else:
                reads = os.path.join(tmp_dir, f"{run}.fastq")
                print(
                    f"  {sample} ({run}): fetching the first {args.spots} reads with fastq-dump"
                )
                if shutil.which("fastq-dump") is None:
                    print(
                        f"  WARNING: {run} is not in --reads-dir and fastq-dump isn't on PATH",
                        file=sys.stderr,
                    )
                    return None
                with open(reads, "w") as fh, open(log, "w") as log_fh:
                    dump = subprocess.run(
                        ["fastq-dump", "-X", str(args.spots), "--stdout", run],
                        stdout=fh,
                        stderr=log_fh,
                    )
                if dump.returncode != 0 or os.path.getsize(reads) == 0:
                    print(
                        f"  WARNING: fastq-dump failed for {run}, see {log}",
                        file=sys.stderr,
                    )
                    return None

            with open(log, "a") as log_fh:
                detect = subprocess.run(
                    [
                        sys.executable,
                        args.detect_script,
                        "--reads",
                        reads,
                        "--sample",
                        sample,
                        "--library_id",
                        library_id,
                        "--threads",
                        str(args.threads),
                        "--out",
                        report + ".tmp",
                    ],
                    stderr=log_fh,
                )
            if detect.returncode != 0:
                print(
                    f"  WARNING: read-type detection failed for {run}, see {log}",
                    file=sys.stderr,
                )
                return None
            os.replace(report + ".tmp", report)
        finally:
            shutil.rmtree(tmp_dir, ignore_errors=True)

    return pd.read_csv(report, sep="\t", dtype=str).iloc[0].to_dict()


def add_read_types(table, args):
    """Fills the read-type columns for rows that have long reads but no long_read_type yet."""
    for column in READ_TYPE_COLUMNS:
        if column not in table.columns:
            table[column] = np.nan
    table[READ_TYPE_COLUMNS] = table[READ_TYPE_COLUMNS].astype(object)

    todo = table["long_filename"].notna() & (
        table["long_read_type"].isna()
        | (table["long_read_type"].astype(str).str.strip() == "")
    )
    if args.no_read_type or not todo.any():
        return table

    for index in table.index[todo]:
        row = table.loc[index]
        run = str(row["long_filename"]).removesuffix(".fastq.gz")
        result = detect_read_type(run, str(row["sample"]), str(row["library_ID"]), args)
        if result is None:
            table.loc[index, "read_type_notes"] = (
                "detection failed, see "
                + os.path.join(READ_TYPE_DIR, f"{run}_read_type.log")
            )
            continue

        detected = result["detected_read_type"]
        confident = result["confidence"] == "confident"
        table.loc[index, "detected_read_type"] = detected
        table.loc[index, "read_type_confidence"] = result["confidence"]
        table.loc[index, "read_vs_read_identity"] = result["read_vs_read_identity"]
        table.loc[index, "read_type_notes"] = result["notes"]
        if confident or args.accept_ambiguous:
            table.loc[index, "long_read_type"] = detected

    return table


def report_read_types(table, label):
    """Prints the samples that still have no long_read_type (ambiguous or failed detection)."""
    if "long_read_type" not in table.columns:
        return
    long_rows = table[table["long_filename"].notna()]
    missing = long_rows[long_rows["long_read_type"].isna()]
    for _, row in missing.iterrows():
        reason = (
            row["read_type_notes"]
            if isinstance(row["read_type_notes"], str)
            else "not checked"
        )
        guess = (
            f" (best guess {row['detected_read_type']})"
            if isinstance(row["detected_read_type"], str)
            else ""
        )
        print(f"  NO READ TYPE ({label}): {row['sample']}{guess}: {reason}")
    if len(missing):
        print(
            f"  Fill in long_read_type for these by hand (ont_r9, ont_r10, pacbio_clr or pacbio_hifi); "
            f"the assembly pipeline won't assemble them until it is set."
        )


def update_sample_table(path, new_samples, args, read_types):
    """Appends new samples to a sample table (existing rows win), then fills in read types."""
    existing = None
    if os.path.exists(path):
        try:
            existing = pd.read_csv(path)
        except pd.errors.EmptyDataError:
            existing = None  # an emptied table (no header line) is treated as a new one
    if existing is not None:
        combined = (
            pd.concat([existing, new_samples])
            .drop_duplicates(subset=["BioSample"])
            .reset_index(drop=True)
        )
        # Rows written before the NCBI columns existed get them from this download
        for column in ["ncbi_platform", "ncbi_model"]:
            if column in new_samples.columns:
                lookup = new_samples.set_index("BioSample")[column]
                combined[column] = combined[column].fillna(
                    combined["BioSample"].map(lookup)
                )
    else:
        os.makedirs(os.path.dirname(path), exist_ok=True)
        combined = new_samples.reset_index(drop=True)

    if read_types:
        combined = add_read_types(combined, args)
        report_read_types(combined, os.path.basename(path))
    combined.to_csv(path, index=False)


def parse_bioproject_metadata(bioproject, args):

    bioproject_metadata_table = fetch_bioproject_metadata(bioproject)

    bioproject_metadata_table = (
        bioproject_metadata_table[
            [
                "bases",
                "BioProject",
                "BioSample",
                "SampleName",
                "LibraryStrategy",
                "LibrarySource",
                "LibraryLayout",
                "Run",
                "ReleaseDate",
                "Platform",
                "Model",
            ]
        ]
        .query('LibraryStrategy == "WGS" and LibrarySource == "GENOMIC"')
        .assign(
            short_R1_filename=lambda x: np.where(
                x["LibraryLayout"] == "PAIRED", x["Run"] + "_1.fastq.gz", np.nan
            ),
            short_R2_filename=lambda x: np.where(
                x["LibraryLayout"] == "PAIRED", x["Run"] + "_2.fastq.gz", np.nan
            ),
            long_filename=lambda x: np.where(
                x["LibraryLayout"] == "SINGLE", x["Run"] + ".fastq.gz", np.nan
            ),
            ncbi_platform=lambda x: np.where(
                x["LibraryLayout"] == "SINGLE", x["Platform"], np.nan
            ),
            ncbi_model=lambda x: np.where(
                x["LibraryLayout"] == "SINGLE", x["Model"], np.nan
            ),
        )
        .groupby(["BioSample", "LibraryLayout"])
        .apply(lambda x: x.nlargest(1, "bases"), include_groups=False)
        .reset_index()
        .assign(
            sample=lambda x: x["SampleName"].str.replace(r"[-\s.]", "_", regex=True),
            library_ID=lambda x: pd.to_datetime(x["ReleaseDate"]).dt.strftime("%Y%m%d")
            + "-"
            + x["BioProject"],
        )
        .groupby("BioSample")
        .agg(
            BioProject=("BioProject", "first"),
            sample=("sample", "first"),
            library_ID=("library_ID", "first"),
            short_R1_filename=("short_R1_filename", "first"),
            short_R2_filename=("short_R2_filename", "first"),
            long_filename=("long_filename", "first"),
            ncbi_platform=("ncbi_platform", "first"),
            ncbi_model=("ncbi_model", "first"),
        )
        .reset_index()
    )

    bioproject_hybrid_samples = bioproject_metadata_table[
        bioproject_metadata_table[
            ["short_R1_filename", "short_R2_filename", "long_filename"]
        ]
        .notna()
        .all(axis=1)
    ]

    bioproject_long_samples = bioproject_metadata_table[
        bioproject_metadata_table[["short_R1_filename", "short_R2_filename"]]
        .isna()
        .any(axis=1)
        & bioproject_metadata_table["long_filename"].notna()
    ]

    bioproject_short_samples = bioproject_metadata_table[
        bioproject_metadata_table[["short_R1_filename", "short_R2_filename"]]
        .notna()
        .all(axis=1)
        & bioproject_metadata_table["long_filename"].isna()
    ].drop(columns=["ncbi_platform", "ncbi_model"])

    update_sample_table(
        "samples/hybrid_assembly/bioproject_hybrid_samples.csv",
        bioproject_hybrid_samples,
        args,
        read_types=True,
    )
    update_sample_table(
        "samples/long_assembly/bioproject_long_samples.csv",
        bioproject_long_samples,
        args,
        read_types=True,
    )
    update_sample_table(
        "samples/short_assembly/bioproject_short_samples.csv",
        bioproject_short_samples,
        args,
        read_types=False,
    )

    print("Finished downloading and parsing ", bioproject)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__description__)
    parser.add_argument("bioproject", help="BioProject accesion")
    parser.add_argument(
        "--no-read-type",
        action="store_true",
        help="don't detect long-read types (the read-type columns are left empty)",
    )
    parser.add_argument(
        "--reads-dir",
        default=None,
        help="directory with already-downloaded long reads ({Run}.fastq.gz); runs found there aren't downloaded",
    )
    parser.add_argument(
        "--spots",
        type=int,
        default=15000,
        help="reads to stream with fastq-dump -X for each long-read run (default: 15000)",
    )
    parser.add_argument(
        "--threads", type=int, default=4, help="threads for minimap2 (default: 4)"
    )
    parser.add_argument(
        "--accept-ambiguous",
        action="store_true",
        help="write the best guess into long_read_type even when the detection is ambiguous",
    )
    parser.add_argument(
        "--detect-script",
        default=DETECT_SCRIPT,
        help="path to detect_long_read_type.py (default: next to this script)",
    )
    args = parser.parse_args()

    if not args.no_read_type:
        needed = ["minimap2"] + ([] if args.reads_dir else ["fastq-dump"])
        problems = [
            f"{tool} is not on PATH" for tool in needed if shutil.which(tool) is None
        ]
        if not os.path.exists(args.detect_script):
            problems.append(f"{args.detect_script} does not exist")
        if problems:
            sys.exit(
                "Error: read-type detection can't run: "
                + "; ".join(problems)
                + ". Fix that, or use --no-read-type to skip it."
            )

    parse_bioproject_metadata(args.bioproject, args)
