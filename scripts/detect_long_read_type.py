#!/usr/bin/env python3
"""
Work out a sample's long-read type (ont_r9, ont_r10, pacbio_clr or pacbio_hifi) from the reads
themselves, without trusting the platform recorded in NCBI/SRA.

Three kinds of evidence are collected:

 1. Read names. PacBio names reads movie/zmw/ccs (HiFi) or movie/zmw/start_end (CLR subreads).
    ONT reads are UUIDs, often followed by tags such as runid=, ch= or a basecall model that names
    the pore (r9.4.1 or r10.4.1). Reads downloaded with fasterq-dump usually lose their original
    names (they become e.g. "SRR0000001.3 3 length=3784"), so this is often uninformative.

 2. Quality strings. PacBio Sequel/Revio CLR subreads carry no base qualities, so every base is
    '!' (Q0). PacBio HiFi qualities go up to Q93, whereas ONT basecallers put fewer than 0.1% of
    bases above Q50. Constant qualities (for example SRA Lite's all-Q30) carry no information.

 3. Measured accuracy. A few hundred reads are aligned to ~25 Mb of other reads from the same file
    (minimap2 ava-ont with base-level alignment), and the median read-vs-read identity is taken.
    This needs no reference genome and does not depend on names, qualities or metadata.
    Typical per-read error: PacBio HiFi under 1%, ONT R10.4.1 sup about 1-2%, ONT R9.4.1 about
    5-8%, PacBio CLR about 10-15%. Read-vs-read identity counts the errors of both reads, but ONT
    errors are partly systematic (two reads often share them) and alignment ends are clipped, so
    identity falls somewhere between 1 - 2 x and 1 - 1 x the per-read error. The cut-offs below
    sit between the ranges this gives for each technology; the approx_read_error column is the
    rough (1 - identity) / 2.

The platform comes from the names if they show it, otherwise from the qualities, otherwise from
the accuracy range. Within a platform, the accuracy decides between the two read types, because
that is what the assemblers' settings are tuned for (Flye's --nano-hq, for example, is for ONT
reads with under 5% error, whatever the pore).

The result is written as a two-line TSV (header + one row). A sample is marked "ambiguous" when
the evidence conflicts, when the identity sits near a cut-off, when the platform can't be told
and it matters, or when too few reads overlapped to measure accuracy. The script always exits 0
when it could read the input; acting on an ambiguous call is left to the caller.

Requires Python 3.8+ (standard library only) and minimap2 on PATH.
"""

import argparse
import collections
import gzip
import math
import os
import re
import shutil
import statistics
import subprocess
import sys
import tempfile

READ_TYPES = ("ont_r9", "ont_r10", "pacbio_clr", "pacbio_hifi")

# Read-vs-read identity cut-offs (see the docstring for the reasoning)
VERY_HIGH = 0.975   # at or above: PacBio HiFi, or ONT R10 sup/duplex
ONT_R10 = 0.93      # ONT at or above: ont_r10 settings; below: ont_r9 settings
NOISY = 0.86        # below: CLR-level accuracy
GRAY = 0.01         # within this of ONT_R10 or NOISY the call is ambiguous
PACBIO_HIFI = 0.95  # PacBio at or above: pacbio_hifi; below: pacbio_clr
PACBIO_GRAY = (0.90, 0.97)  # PacBio between these: unusually good CLR or poor CCS, ambiguous

MIN_QUERIES = 30    # query reads with at least one overlap needed to trust the identity

COLUMNS = ["library_ID", "sample", "read_type", "read_type_source", "detected_read_type",
           "confidence", "platform", "platform_evidence", "read_names", "pore_in_names",
           "quality_format", "mean_read_q", "read_vs_read_identity", "approx_read_error",
           "overlap_queries", "reads_sampled", "median_read_length", "read_n50", "notes"]


def open_text(path):
    with open(path, "rb") as fh:
        magic = fh.read(2)
    if magic == b"\x1f\x8b":
        return gzip.open(path, "rt", errors="replace")
    return open(path, "rt", errors="replace")


def iterate_reads(path):
    """Yields (header, sequence, quality or None) from a FASTQ or FASTA file."""
    with open_text(path) as fh:
        first = fh.readline()
        if not first:
            return
        if first.startswith("@"):
            header = first
            while header:
                seq = fh.readline().rstrip("\n\r")
                fh.readline()
                qual = fh.readline().rstrip("\n\r")
                yield header[1:].rstrip("\n\r"), seq, qual
                header = fh.readline()
        elif first.startswith(">"):
            header, parts = first[1:].rstrip("\n\r"), []
            for line in fh:
                if line.startswith(">"):
                    yield header, "".join(parts), None
                    header, parts = line[1:].rstrip("\n\r"), []
                else:
                    parts.append(line.strip())
            yield header, "".join(parts), None
        else:
            sys.exit(f"Error: {path} is neither FASTQ nor FASTA")


# ── Read names ───────────────────────────────────────────────────────────────
PACBIO_NAME = re.compile(r"\bm\d+[A-Za-z]?_\d{6}_\d{6}(?:_s\d+)?/\d+/(ccs|\d+_\d+)")
UUID = re.compile(r"\b[0-9a-f]{8}-[0-9a-f]{4}-[0-9a-f]{4}-[0-9a-f]{4}-[0-9a-f]{12}\b")
ONT_TAG = re.compile(r"(?:^|\s)(?:runid=|ch=\d|start_time=|flow_cell_id=|sampleid=|"
                     r"basecall_model_version_id=|model_version_id=|parent_read_id=|"
                     r"ch:i:|st:Z:|fn:Z:|qs:f:|RG:Z:)")
PORE = re.compile(r"(?:^|[\s_=:@])(?:dna_)?(r9\.4\.1|r941|r9\.4|r10\.4\.1|r1041|r10\.4|r10\.3|r103)"
                  r"(?=[_@.\s]|$)", re.IGNORECASE)
BASECALL_MODE = re.compile(r"_(fast|hac|sup)(?=[@_.\s]|$)")
SRA_RENAMED = re.compile(r"^\S+\.\d+(?: \d+)? length=\d+$")


def analyse_names(headers):
    counts = collections.Counter()
    for h in headers:
        m = PACBIO_NAME.search(h)
        if m:
            counts["pacbio_hifi" if m.group(1) == "ccs" else "pacbio_clr"] += 1
        elif UUID.search(h) or ONT_TAG.search(h):
            counts["ont"] += 1
        elif SRA_RENAMED.match(h):
            counts["sra_renamed"] += 1
        else:
            counts["other"] += 1
        p = PORE.search(h)
        if p:
            counts["r9" if p.group(1).lower().startswith("r9") else "r10"] += 1
            mode = BASECALL_MODE.search(h, p.end())
            if mode:
                counts["mode_" + mode.group(1)] += 1

    n = len(headers) or 1
    platform_votes = {k: counts[k] for k in ("pacbio_hifi", "pacbio_clr", "ont") if counts[k]}
    pore_votes = {k: counts[k] for k in ("r9", "r10") if counts[k]}
    names = {"platform": None, "pore": None, "mode": None, "description": None, "conflict": None}
    modes = {k[5:]: v for k, v in counts.items() if k.startswith("mode_")}
    if modes:
        names["mode"] = max(modes.items(), key=lambda kv: kv[1])[0]

    if platform_votes:
        top, top_n = max(platform_votes.items(), key=lambda kv: kv[1])
        if top_n >= 0.5 * n:
            names["platform"] = top
        others = {k: v for k, v in platform_votes.items() if k != top and v >= 0.05 * n}
        if others:
            names["conflict"] = "read names mix " + ", ".join(sorted(platform_votes))
    if pore_votes:
        top, top_n = max(pore_votes.items(), key=lambda kv: kv[1])
        if top_n >= 0.5 * n:
            names["pore"] = top
        if len(pore_votes) > 1 and min(pore_votes.values()) >= 0.05 * n:
            names["conflict"] = "read names mix R9 and R10 basecalling models"

    if names["platform"] == "pacbio_hifi":
        names["description"] = "PacBio CCS names (movie/zmw/ccs)"
    elif names["platform"] == "pacbio_clr":
        names["description"] = "PacBio subread names (movie/zmw/start_end)"
    elif names["platform"] == "ont":
        model = f"{names['pore'].upper()} {names['mode'] or ''}".strip()
        names["description"] = "ONT read IDs" + (f", {model} basecalling model" if names["pore"] else "")
    elif counts["sra_renamed"] >= 0.5 * n:
        names["description"] = "renamed by SRA (no platform information)"
    else:
        names["description"] = "unrecognised"
    return names


# ── Quality strings ──────────────────────────────────────────────────────────
ERROR_PROB = {c: 10 ** (-(c - 33) / 10) for c in range(33, 127)}


def analyse_qualities(char_counts, read_mean_qs):
    """char_counts: Counter of quality byte values over all sampled bases."""
    if not char_counts:
        return {"format": "none (FASTA)", "evidence": None, "mean_read_q": None}
    total = sum(char_counts.values())
    distinct = len(char_counts)
    frac_q60 = sum(v for k, v in char_counts.items() if k - 33 >= 60) / total
    frac_q0 = char_counts.get(33, 0) / total
    mean_q = round(statistics.median(read_mean_qs), 1) if read_mean_qs else None

    if frac_q0 > 0.99:
        return {"format": "all Q0 (no base qualities)", "evidence": "pacbio_clr", "mean_read_q": None}
    if distinct <= 3:
        return {"format": f"constant ({distinct} values, e.g. SRA Lite)", "evidence": None, "mean_read_q": None}
    if frac_q60 >= 0.05:
        return {"format": f"{100 * frac_q60:.0f}% of bases >= Q60", "evidence": "pacbio_hifi", "mean_read_q": mean_q}
    if distinct >= 20 and frac_q60 < 0.005:
        return {"format": f"continuous, {distinct} values, max mostly <= Q50", "evidence": "ont", "mean_read_q": mean_q}
    return {"format": f"binned ({distinct} values)", "evidence": None, "mean_read_q": mean_q}


# ── Read-vs-read identity ────────────────────────────────────────────────────
def overlap_identity(target_fa, query_fa, threads, minimap2, log):
    cmd = [minimap2, "-c", "-x", "ava-ont", "--dual=yes", "-t", str(threads), target_fa, query_fa]
    log.write("Running: " + " ".join(cmd) + "\n")
    log.flush()
    proc = subprocess.run(cmd, stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True)
    if proc.returncode != 0:
        log.write(proc.stderr)
        sys.exit("Error: minimap2 failed, see the log")
    per_query = collections.defaultdict(list)
    for line in proc.stdout.splitlines():
        f = line.split("\t")
        if len(f) < 11:
            continue
        block = int(f[10])
        if block >= 1000:
            per_query[f[0]].append(int(f[9]) / block)
    medians = sorted(statistics.median(v) for v in per_query.values())
    if len(medians) < MIN_QUERIES:
        return None, len(medians), None
    spread = (medians[len(medians) // 10], medians[(9 * len(medians)) // 10])
    return statistics.median(medians), len(medians), spread


# ── Decision ─────────────────────────────────────────────────────────────────
def decide(names, quals, identity, lengths):
    """Returns (read_type, confidence, platform, platform_evidence, notes)."""
    notes, ambiguous = [], []

    # Platform: names, then qualities, then (below) the accuracy range
    platform, evidence = None, None
    if names["platform"]:
        platform = "pacbio" if names["platform"].startswith("pacbio") else "ont"
        evidence = "read names"
    q_platform = None
    if quals["evidence"]:
        q_platform = "pacbio" if quals["evidence"].startswith("pacbio") else "ont"
        if platform is None:
            platform, evidence = q_platform, "quality strings"
        elif q_platform != platform:
            ambiguous.append(f"read names say {platform.upper()} but quality strings look {q_platform.upper()}")
        else:
            evidence = "read names + quality strings"
    if names["conflict"]:
        ambiguous.append(names["conflict"])

    if identity is None:
        ambiguous.append("too few reads overlapped to measure accuracy (low depth?)")
        # Fall back on names/qualities alone
        if names["platform"] in ("pacbio_hifi", "pacbio_clr"):
            return names["platform"], "ambiguous", "pacbio", evidence, notes + ambiguous
        if quals["evidence"] in ("pacbio_hifi", "pacbio_clr"):
            return quals["evidence"], "ambiguous", "pacbio", evidence, notes + ambiguous
        if platform == "ont":
            rt = "ont_r9" if names["pore"] == "r9" else "ont_r10"
            return rt, "ambiguous", "ont", evidence, notes + ambiguous
        return "ont_r10", "ambiguous", "unknown", "none", notes + ambiguous

    if platform is None:
        # Infer platform from the accuracy range
        if identity >= VERY_HIGH:
            long_and_tight = (lengths["median"] >= 8000 and lengths["cv"] < 0.5)
            platform = "pacbio" if long_and_tight else "ont"
            evidence = "accuracy + read length profile (weak)"
            ambiguous.append("accuracy fits both PacBio HiFi and ONT R10 sup/duplex and nothing else "
                             f"identifies the platform; guessed {platform.upper()} from the read lengths")
        elif identity >= NOISY:
            platform, evidence = "ont", "accuracy range (weak)"
            notes.append("platform not identifiable from names or qualities; accuracy is in the ONT range")
            if identity < NOISY + GRAY:
                ambiguous.append(f"identity {identity:.3f} is near the ONT R9 / PacBio CLR boundary ({NOISY})")
        else:
            platform, evidence = "pacbio", "accuracy range (weak)"
            ambiguous.append(f"identity {identity:.3f} is CLR-level and nothing identifies the platform: "
                             "PacBio CLR or old/noisy ONT (both get raw-read settings)")

    if platform == "pacbio":
        read_type = "pacbio_hifi" if identity >= PACBIO_HIFI else "pacbio_clr"
        if PACBIO_GRAY[0] <= identity < PACBIO_GRAY[1]:
            ambiguous.append(f"identity {identity:.3f} is between typical CLR and HiFi accuracy")
        hint = names["platform"] if names["platform"] and names["platform"].startswith("pacbio") else quals["evidence"]
        if hint in ("pacbio_hifi", "pacbio_clr") and hint != read_type:
            ambiguous.append(f"{evidence} suggest {hint} but measured accuracy fits {read_type}")
    else:
        read_type = "ont_r10" if identity >= ONT_R10 else "ont_r9"
        if abs(identity - ONT_R10) < GRAY:
            ambiguous.append(f"identity {identity:.3f} is near the R9/R10 accuracy cut-off ({ONT_R10})")
        if identity < NOISY:
            notes.append("unusually noisy for ONT")
        if names["pore"] == "r10" and read_type == "ont_r9":
            ambiguous.append("read names give an R10 model but accuracy is R9-level (fast basecalling?)")
        if names["pore"] == "r9" and read_type == "ont_r10":
            notes.append("R9.4.1 reads with R10-level accuracy (sup basecalling); ont_r10 settings suit them "
                         "(Flye's --nano-hq is meant for any ONT reads under 5% error)")

    confidence = "ambiguous" if ambiguous else "confident"
    return read_type, confidence, platform, evidence, notes + ambiguous


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--reads", required=True, help="long reads (FASTQ or FASTA, optionally gzipped)")
    ap.add_argument("--sample", required=True)
    ap.add_argument("--library_id", default="NA")
    ap.add_argument("--out", required=True, help="output TSV (header + one row)")
    ap.add_argument("--override", default="", help="read type from the sample sheet; empty = use detection")
    ap.add_argument("--threads", type=int, default=4)
    ap.add_argument("--minimap2", default="minimap2")
    ap.add_argument("--target_bases", type=float, default=25e6, help="bases of reads to align against [25e6]")
    ap.add_argument("--query_reads", type=int, default=300, help="reads to align [300]")
    args = ap.parse_args()

    override = (args.override or "").strip()
    if override.lower() in ("nan", "none", "auto", "na"):
        override = ""
    if override and override not in READ_TYPES:
        sys.exit(f"Error: {args.sample}: long_read_type must be one of {', '.join(READ_TYPES)} or empty, not {override!r}")
    if shutil.which(args.minimap2) is None:
        sys.exit(f"Error: {args.minimap2} not found on PATH")

    log = sys.stderr
    tmp = tempfile.mkdtemp(prefix="read_type_")
    target_fa, query_fa = os.path.join(tmp, "target.fa"), os.path.join(tmp, "query.fa")
    headers, lengths, read_mean_qs = [], [], []
    qual_counts = collections.Counter()
    target_bases, n_query, n_reads, n_target = 0, 0, 0, 0
    max_bases_read = 10 * args.target_bases

    try:
        bases_read = 0
        with open(target_fa, "w") as tf, open(query_fa, "w") as qf:
            for header, seq, qual in iterate_reads(args.reads):
                n_reads += 1
                length = len(seq)
                bases_read += length
                lengths.append(length)
                if len(headers) < 2000:
                    headers.append(header)
                if qual is not None and len(read_mean_qs) < 4000 and length > 0:
                    c = collections.Counter(qual.encode("ascii", "replace"))
                    qual_counts.update(c)
                    err = sum(ERROR_PROB.get(k, 1.0) * v for k, v in c.items()) / length
                    read_mean_qs.append(-10 * math.log10(max(err, 1e-10)))
                if length >= 1000:
                    if length >= 3000 and n_query < args.query_reads and n_reads % 10 == 0:
                        qf.write(f">q{n_reads}\n{seq}\n")
                        n_query += 1
                    elif target_bases < args.target_bases:
                        tf.write(f">t{n_reads}\n{seq}\n")
                        target_bases += length
                        n_target += 1
                if (n_query >= args.query_reads and target_bases >= args.target_bases) or bases_read > max_bases_read:
                    break
        if n_reads == 0:
            sys.exit(f"Error: no reads in {args.reads}")

        log.write(f"{args.sample}: sampled {n_reads} reads; aligning {n_query} reads against "
                  f"{n_target} reads ({target_bases / 1e6:.1f} Mb)\n")
        identity, n_overlap_queries, spread = (None, 0, None)
        if n_query > 0 and n_target > 0:
            identity, n_overlap_queries, spread = overlap_identity(target_fa, query_fa, args.threads, args.minimap2, log)
    finally:
        shutil.rmtree(tmp, ignore_errors=True)

    sorted_lengths = sorted(lengths, reverse=True)
    half, running, n50 = sum(lengths) / 2, 0, 0
    for length in sorted_lengths:
        running += length
        if running >= half:
            n50 = length
            break
    mean_len = statistics.mean(lengths)
    length_info = {"median": statistics.median(lengths), "n50": n50,
                   "cv": statistics.pstdev(lengths) / mean_len if mean_len else 0}

    names = analyse_names(headers)
    quals = analyse_qualities(qual_counts, read_mean_qs)
    detected, confidence, platform, evidence, notes = decide(names, quals, identity, length_info)

    if override:
        read_type, source = override, "sample_sheet"
        if override != detected:
            notes.insert(0, f"sample sheet says {override}, detection says {detected} ({confidence})")
    else:
        read_type, source = detected, "detected"

    row = {
        "library_ID": args.library_id,
        "sample": args.sample,
        "read_type": read_type,
        "read_type_source": source,
        "detected_read_type": detected,
        "confidence": confidence,
        "platform": platform,
        "platform_evidence": evidence or "none",
        "read_names": names["description"],
        "pore_in_names": names["pore"] or "NA",
        "quality_format": quals["format"],
        "mean_read_q": "NA" if quals["mean_read_q"] is None else quals["mean_read_q"],
        "read_vs_read_identity": "NA" if identity is None else f"{identity:.4f}",
        "approx_read_error": "NA" if identity is None else f"{100 * (1 - identity) / 2:.1f}%",
        "overlap_queries": n_overlap_queries,
        "reads_sampled": n_reads,
        "median_read_length": int(length_info["median"]),
        "read_n50": n50,
        "notes": "; ".join(notes) if notes else ".",
    }
    with open(args.out, "w") as out:
        out.write("\t".join(COLUMNS) + "\n")
        out.write("\t".join(str(row[c]).replace("\t", " ") for c in COLUMNS) + "\n")

    log.write("\n".join(f"  {c}: {row[c]}" for c in COLUMNS) + "\n")
    if spread:
        log.write(f"  per-read identity spread (10th-90th percentile of query reads): {spread[0]:.3f}-{spread[1]:.3f}\n")


if __name__ == "__main__":
    main()
