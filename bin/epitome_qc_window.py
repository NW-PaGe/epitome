#!/usr/bin/env python3
"""
epitome_qc_window.py - QC with a RefSeq-anchored length window. changed minimum canonical sequences to 3, and added --fallback-all option.

Takes the same input as epitome_qc.py (one taxon + segment per JSONL.GZ) and writes
the same two files, so epitome_cluster.py and epitome_summary.py run unchanged:

    {taxon}-{segment}.qc.jsonl.gz   per-sequence QC results (seq_id, accessions, ...)
    {taxon}-{segment}.qc.fa.gz      sequences that passed, headed by seq_id

What changes is the length rule. Instead of a z-score built from the spread of the
data, a sequence passes if its length is within +/- TOLERANCE (default 10%) of the
median length of the canonical (RefSeq) sequences. Canonical sequences are held to
the same rules as everything else, and any that fail are logged and written to the
manifest so they cannot disappear unnoticed.

Also written: {taxon}-{segment}.qc.manifest.json (anchor, window, thresholds, counts).
"""
from __future__ import annotations

import argparse
import gzip
import hashlib
import json
import os
import re
import statistics
import sys
from collections import defaultdict
from typing import Any, Dict, List, Optional, Tuple

from epitome_utils import (
    logging_config,
    normalize_keys,
    plot_distribution,
    read_csv,
    sanitize_filename,
)

LOGGER = logging_config()
VERSION = "3.0"

LEGAL_BASE_RE = re.compile(r"[-ATCGRYSWKMBDHVN]")


# ---------------------------------------------------------------------------
# Loading, exclusions, consolidation (same behavior as epitome_qc.py)
# ---------------------------------------------------------------------------

def open_text(path: str):
    if path.endswith(".gz"):
        return gzip.open(path, "rt", encoding="utf-8")
    return open(path, "rt", encoding="utf-8")


def load_input(path: str) -> Tuple[Dict[str, Dict[str, Any]], List[Dict[str, Any]], Tuple[str, str]]:
    """Read the JSONL(.gz). Returns (metadata by accession, sequences, (taxon, segment))."""
    LOGGER.info("Loading file: %s", path)
    metadata: Dict[str, Dict[str, Any]] = {}
    seqs: List[Dict[str, Any]] = []
    taxon_segment = set()
    skipped = 0

    with open_text(path) as f:
        for line in f:
            line = line.strip()
            if not line:
                continue
            entry = json.loads(line)
            if not (isinstance(entry, dict) and "accession" in entry):
                continue
            if not entry.get("sequence"):
                skipped += 1
                continue
            acc = str(entry["accession"])
            metadata[acc] = {k: v for k, v in entry.items() if k not in ("accession", "sequence")}
            seq = entry["sequence"].upper()
            seqs.append({"sequence": seq, "length": len(seq), "accession": acc})
            if entry.get("taxon") and entry.get("segment"):
                taxon_segment.add((entry["taxon"], entry["segment"]))

    if skipped:
        LOGGER.warning("Skipped %d records with no sequence", skipped)
    if len(taxon_segment) != 1:
        raise ValueError(f"One taxon / segment required, found {sorted(taxon_segment)}")

    LOGGER.info("Loaded %d records from %s", len(seqs), path)
    return metadata, seqs, next(iter(taxon_segment))


def exclude_seqs(seqs: List[Dict[str, Any]], exclusions_path: str) -> List[Dict[str, Any]]:
    """Drop sequences whose accession appears in a CSV with an 'accession' column."""
    rows = [normalize_keys(r) for r in read_csv(exclusions_path)]
    excluded = {r["accession"] for r in rows if r.get("accession")}
    if not excluded:
        LOGGER.info('No valid "accession" values found in %s; skipping exclusion.', exclusions_path)
        return seqs
    keep = [s for s in seqs if s["accession"] not in excluded]
    LOGGER.info("Excluded %d sequences using %s", len(seqs) - len(keep), exclusions_path)
    return keep


def consolidate_seqs(seqs: List[Dict[str, Any]]) -> List[Dict[str, Any]]:
    """Group identical sequences. Returns records with seq_id, sequence, length, accessions."""
    grouped: Dict[Tuple[str, int], List[str]] = defaultdict(list)
    for s in seqs:
        grouped[(s["sequence"], s["length"])].append(s["accession"])
    data = [
        {"seq_id": i, "sequence": key[0], "length": key[1], "accessions": accs}
        for i, (key, accs) in enumerate(grouped.items(), start=1)
    ]
    LOGGER.info("Consolidated %d to %d unique sequences", len(seqs), len(data))
    return data


# ---------------------------------------------------------------------------
# Length anchor and checks
# ---------------------------------------------------------------------------

def canonical_accessions(d: Dict[str, Any], metadata: Dict[str, Dict[str, Any]]) -> List[str]:
    return [a for a in d["accessions"] if metadata.get(a, {}).get("canonical") is True]


def pick_anchor(
    data: List[Dict[str, Any]],
    metadata: Dict[str, Dict[str, Any]],
    min_canonical: int,
    anchor_length: Optional[float],
    fallback_all: bool,
) -> Tuple[float, str, int]:
    """Return (anchor length, basis label, number of sequences the anchor is based on)."""
    if anchor_length:
        LOGGER.info("Using user-supplied anchor length: %s", anchor_length)
        return float(anchor_length), "user-supplied", 0

    canon = [d["length"] for d in data if canonical_accessions(d, metadata)]
    if canon and len(canon) >= min_canonical:
        anchor = float(statistics.median(canon))
        LOGGER.info("Anchor: median of %d canonical unique sequences = %.1f", len(canon), anchor)
        return anchor, "canonical", len(canon)

    msg = (f"Only {len(canon)} canonical sequence(s) (need >= {min_canonical}) to set the length window.")
    if fallback_all and data:
        anchor = float(statistics.median(d["length"] for d in data))
        LOGGER.warning("%s Falling back to the median of ALL sequences (%.1f). "
                       "Check the result: fragments can pull this off target.", msg, anchor)
        return anchor, "all (fallback)", len(data)

    LOGGER.error("%s Supply --anchor-length, add a RefSeq record, or use --fallback-all.", msg)
    sys.exit(2)


def evaluate(
    data: List[Dict[str, Any]],
    metadata: Dict[str, Dict[str, Any]],
    anchor: float,
    tolerance: float,
    amb_thresh: float,
) -> Dict[str, Any]:
    """Add QC fields to each consolidated record and return summary counters."""
    lower, upper = anchor * (1 - tolerance), anchor * (1 + tolerance)
    counts = dict(total=len(data), passed=0, fail_any=0, fail_illegal=0, fail_amb=0,
                  fail_len=0, multi=0)
    edge: List[Tuple[float, int, List[str]]] = []
    canonical_failures: List[Dict[str, Any]] = []

    for d in data:
        seq, length = d["sequence"], d["length"]
        illegal = sorted(set(re.sub(LEGAL_BASE_RE, "", seq)))
        amb_ratio = (seq.count("N") / length) if length else 1.0
        dev = (length - anchor) / anchor if anchor else 0.0

        fail_illegal = bool(illegal)
        fail_amb = amb_ratio > amb_thresh
        fail_len = not (lower <= length <= upper)

        d["illegal_bases"] = {"filter": [], "value": illegal,
                              "status": "fail" if fail_illegal else "pass"}
        d["amb_ratio"] = {"filter": amb_thresh, "value": amb_ratio,
                          "status": "fail" if fail_amb else "pass"}
        d["length_check"] = {"filter": tolerance, "value": dev, "length": length,
                             "anchor": anchor, "lower": lower, "upper": upper,
                             "status": "fail" if fail_len else "pass"}

        n_fail = int(fail_illegal) + int(fail_amb) + int(fail_len)
        if n_fail == 0:
            counts["passed"] += 1
        else:
            counts["fail_any"] += 1
            counts["multi"] += int(n_fail > 1)
            counts["fail_illegal"] += int(fail_illegal)
            counts["fail_amb"] += int(fail_amb)
            counts["fail_len"] += int(fail_len)
            if fail_len:
                edge.append((min(abs(length - lower), abs(length - upper)), length, d["accessions"]))
            canon = canonical_accessions(d, metadata)
            if canon:
                reasons = [name for name, failed in
                           (("illegal_bases", fail_illegal), ("ambiguous_bases", fail_amb), ("length", fail_len))
                           if failed]
                canonical_failures.append({"seq_id": d["seq_id"], "accessions": canon,
                                           "length": length, "reasons": reasons})

    edge.sort(key=lambda t: t[0])
    return {"counts": counts, "edge": edge, "canonical_failures": canonical_failures,
            "lower": lower, "upper": upper}


# ---------------------------------------------------------------------------
# Output
# ---------------------------------------------------------------------------

def save_output(data: List[Dict[str, Any]], taxon: str, segment: str, outdir: str) -> Tuple[str, List[str]]:
    prefix = os.path.join(outdir, f"{sanitize_filename(taxon)}-{sanitize_filename(segment)}")
    keys = ["seq_id", "illegal_bases", "amb_ratio", "length_check", "accessions"]

    json_file = f"{prefix}.qc.jsonl.gz"
    with gzip.open(json_file, "wt", encoding="utf-8") as f:
        for d in data:
            out = {k: d.get(k) for k in keys}
            out.update({"taxon": taxon, "segment": segment})
            f.write(json.dumps(out, sort_keys=True) + "\n")
    LOGGER.info("Saved QC JSON to %s", json_file)

    passing = [d for d in data
               if d["illegal_bases"]["status"] == "pass"
               and d["amb_ratio"]["status"] == "pass"
               and d["length_check"]["status"] == "pass"]
    if passing:
        fasta_file = f"{prefix}.qc.fa.gz"
        with gzip.open(fasta_file, "wt", encoding="utf-8") as f:
            f.write("\n".join(f">{d['seq_id']}\n{d['sequence']}" for d in passing) + "\n")
        LOGGER.info("Saved passing sequences to %s", fasta_file)
    else:
        LOGGER.warning("All sequences failed QC. No FASTA written.")
    return prefix, [a for d in passing for a in d["accessions"]]


def main() -> None:
    parser = argparse.ArgumentParser(
        description="QC with a RefSeq-anchored length window (+/- tolerance of the canonical median length)")
    parser.add_argument("input", help="JSONL.GZ with one taxon/segment (from epitome_classify.py)")
    parser.add_argument("--tolerance", type=float, default=0.10,
                        help="Allowed fraction above/below the canonical median length (default 0.10)")
    parser.add_argument("--amb_threshold", type=float, default=0.02, help="Max N base ratio")
    parser.add_argument("--min_canonical", type=int, default=3,
                        help="Minimum canonical sequences needed to set the length window (default 3)")
    parser.add_argument("--anchor-length", type=float, default=None,
                        help="Set the anchor length yourself (for taxa with no canonical sequence)")
    parser.add_argument("--fallback-all", action="store_true",
                        help="If there are too few canonical sequences, anchor on the median of ALL sequences "
                             "(off by default: fragments can pull the window off target)")
    parser.add_argument("--exclusions", help="CSV file with accessions to exclude")
    parser.add_argument("--n_edge", type=int, default=5, help="How many near-miss length failures to log")
    parser.add_argument("--outdir", default="./", help="Output directory")
    parser.add_argument("--version", action="version", version=VERSION)
    args = parser.parse_args()

    LOGGER.info("epitome_qc_window v%s", VERSION)
    os.makedirs(args.outdir, exist_ok=True)

    metadata, seqs, (taxon, segment) = load_input(args.input)
    n_records = len(seqs)
    if args.exclusions:
        seqs = exclude_seqs(seqs, args.exclusions)
    data = consolidate_seqs(seqs)

    anchor, basis, n_basis = pick_anchor(data, metadata, args.min_canonical,
                                         args.anchor_length, args.fallback_all)
    res = evaluate(data, metadata, anchor, args.tolerance, args.amb_threshold)
    c, lower, upper = res["counts"], res["lower"], res["upper"]

    lengths = [d["length"] for d in data]
    LOGGER.info("Lengths: min=%d max=%d | anchor=%.1f (%s, n=%d) | window=[%.1f, %.1f] (+/-%.1f%%)",
                min(lengths), max(lengths), anchor, basis, n_basis, lower, upper, args.tolerance * 100)
    try:
        plot_distribution(lengths, os.path.join(args.outdir, f"{taxon}-{segment}.len_dist_input.jpg"),
                          cutoffs=(lower, anchor, upper), xlab="Sequence Length")
    except Exception as e:  # keep QC going, but say why
        LOGGER.warning("Distribution plot not created: %s", e)

    LOGGER.info("Filter summary: total=%d pass=%d fail_any=%d | fail_illegal=%d fail_amb=%d fail_len=%d "
                "(multi_reason_fail=%d)", c["total"], c["passed"], c["fail_any"], c["fail_illegal"],
                c["fail_amb"], c["fail_len"], c["multi"])
    if res["edge"] and args.n_edge > 0:
        near = ", ".join(f"{accs}:{length}" for _, length, accs in res["edge"][:args.n_edge])
        LOGGER.info("Near-miss length fails (closest %d of %d): %s",
                    min(args.n_edge, len(res["edge"])), len(res["edge"]), near)

    cf = res["canonical_failures"]
    if cf:
        LOGGER.warning("%d canonical (RefSeq) sequence(s) FAILED QC:", len(cf))
        for r in cf[:20]:
            LOGGER.warning("  %s length=%d reasons=%s", ",".join(r["accessions"]), r["length"], "+".join(r["reasons"]))
    else:
        LOGGER.info("All canonical sequences passed QC")

    prefix, passing_accessions = save_output(data, taxon, segment, args.outdir)

    manifest = {
        "script": "epitome_qc_window", "version": VERSION,
        "input": os.path.basename(args.input), "taxon": taxon, "segment": segment,
        "records_in": n_records, "unique_sequences": c["total"],
        "anchor_length": anchor, "anchor_basis": basis, "anchor_n": n_basis,
        "tolerance": args.tolerance, "window": [lower, upper],
        "amb_threshold": args.amb_threshold, "min_canonical": args.min_canonical,
        "exclusions": args.exclusions,
        "counts": c, "canonical_failures": cf,
        "passing_accessions_sha256": hashlib.sha256("\n".join(sorted(passing_accessions)).encode()).hexdigest(),
    }
    with open(f"{prefix}.qc.manifest.json", "w", encoding="utf-8") as f:
        json.dump(manifest, f, indent=2)
    LOGGER.info("Saved manifest to %s.qc.manifest.json", prefix)

    print(f"Raw Count: {n_records}\nFinal Count: {c['passed']}")


if __name__ == "__main__":
    main()