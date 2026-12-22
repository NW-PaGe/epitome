#!/usr/bin/env python3
"""Load an existing EPITOME clustering into the stored-cluster tables (one-time baseline).

Reads the old cluster output ({taxon}-{segment}.clusters.jsonl.gz) and the QC output that
fed that clustering run ({taxon}-{segment}.qc.jsonl.gz). Each cluster member in the old
output is a per-run seq_id. The QC file says which accessions are behind each seq_id, and
the database says which sequence fingerprint (seq_sha) each accession has. So:

    cluster member number -> accessions (QC file) -> seq_sha (database)

and then the `clusters` and `cluster_members` tables are filled. Nothing is written if any
member cannot be translated cleanly.
"""
from __future__ import annotations

import argparse
import gzip
import json
import sys
from datetime import datetime, timezone

import duckdb


def read_jsonl(path: str) -> list[dict]:
    with gzip.open(path, "rt", encoding="utf-8") as f:
        return [json.loads(line) for line in f if line.strip()]


def seqid_to_accessions(qc_path: str) -> dict[str, list[str]]:
    """{seq_id as text: [accessions]}. One QC row = one unique sequence."""
    return {str(r["seq_id"]): r["accessions"] for r in read_jsonl(qc_path)}


def seqid_to_sha(con, seq_accs: dict[str, list[str]]):
    """Map each seq_id to its seq_sha. All accessions of one seq_id must share one hash."""
    all_accs = sorted({a for accs in seq_accs.values() for a in accs})
    sha_of = dict(con.execute(
        "SELECT accession, seq_sha FROM sequences WHERE accession IN (SELECT unnest(?))",
        [all_accs]).fetchall())
    mapping, problems = {}, []
    for sid, accs in seq_accs.items():
        shas = {sha_of.get(a) for a in accs}
        if None in shas or len(shas) != 1:
            problems.append((sid, accs[:3], shas))
        else:
            mapping[sid] = next(iter(shas))
    return mapping, problems


def build_rows(cluster_rows: list[dict], mapping: dict[str, str], taxon: str, segment: str, now):
    """Return (cluster_rows, member_rows, missing_ids, duplicate_hashes)."""
    clusters, members, missing, dupes = [], [], [], []
    seen: dict[str, int] = {}
    for r in cluster_rows:
        cid = int(r["cluster"])
        clusters.append((taxon, segment, cid, None, now))   # window_key unknown for old output
        for sid in r["members"]:
            sha = mapping.get(str(sid))
            if sha is None:
                missing.append(sid)
            elif sha in seen:
                dupes.append((sid, sha, seen[sha], cid))
            else:
                seen[sha] = cid
                members.append((taxon, segment, sha, cid, now))
    return clusters, members, missing, dupes


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--db", required=True)
    ap.add_argument("--clusters", required=True, help="{taxon}-{segment}.clusters.jsonl.gz")
    ap.add_argument("--qc", required=True, help="{taxon}-{segment}.qc.jsonl.gz used for that run")
    ap.add_argument("--dry-run", action="store_true", help="Check everything, write nothing")
    args = ap.parse_args()

    cluster_rows = read_jsonl(args.clusters)
    taxon, segment = cluster_rows[0]["taxon"], cluster_rows[0]["segment"]
    seq_accs = seqid_to_accessions(args.qc)
    print(f"{taxon} / {segment}: {len(cluster_rows)} clusters, "
          f"{len(seq_accs)} unique sequences in the QC file")

    con = duckdb.connect(args.db)
    try:
        existing = con.execute(
            "SELECT count(*) FROM clusters WHERE taxon = ? AND segment = ?",
            [taxon, segment]).fetchone()[0]
        if existing:
            sys.exit(f"{existing} clusters already stored for {taxon}/{segment}; "
                     "nothing written. Delete them first if you really want to reload.")

        mapping, problems = seqid_to_sha(con, seq_accs)
        now = datetime.now(timezone.utc).replace(tzinfo=None)
        clusters, members, missing, dupes = build_rows(cluster_rows, mapping, taxon, segment, now)

        sizes = sorted((sum(1 for m in members if m[3] == c[2]) for c in clusters), reverse=True)
        print(f"translated {len(mapping)} of {len(seq_accs)} seq_ids to sequence hashes")
        print(f"clusters: {len(clusters)}  members: {len(members)}  largest sizes: {sizes[:5]}")
        print(f"problems: {len(problems)} seq_ids with a missing or inconsistent hash, "
              f"{len(missing)} members not found, {len(dupes)} duplicate hashes")
        for p in problems[:5]:
            print("  seq_id", p[0], "accessions", p[1], "hashes", p[2])
        for d in dupes[:5]:
            print("  duplicate: seq_id", d[0], "hash", d[1][:12], "clusters", d[2], "and", d[3])

        if problems or missing or dupes:
            sys.exit("Nothing written: fix the problems above first.")
        if args.dry_run:
            print("dry run: nothing written")
            return

        con.begin()
        con.executemany("INSERT INTO clusters VALUES (?, ?, ?, ?, ?)", clusters)
        con.executemany("INSERT INTO cluster_members VALUES (?, ?, ?, ?, ?)", members)
        con.commit()
        print("loaded")
    finally:
        con.close()


if __name__ == "__main__":
    main()