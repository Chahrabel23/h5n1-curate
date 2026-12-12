#!/usr/bin/env python3
"""Harmonise metadata, run sequence QC, and write the curated tables.

Outputs
  curated.tsv   every record, verbatim fields alongside normalised ones, QC metrics,
                status and the rules it tripped
  passed.tsv    the subset with status pass or warn, which is the set downstream
                analysis should use
  flags.tsv     one row per record per flag, so the flag counts in the report are
                traceable back to individual accessions
  run.json      tool versions, threshold version, input checksums
"""

from __future__ import annotations

import argparse
import csv
import hashlib
import json
import platform
import sys
from datetime import datetime, timezone
from pathlib import Path

import yaml
from Bio import Align, SeqIO

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "src"))

from h5n1curate import __version__  # noqa: E402
from h5n1curate.metadata import curate_record  # noqa: E402
from h5n1curate.qc import evaluate  # noqa: E402
from h5n1curate.vocab import Vocabulary  # noqa: E402

METRIC_COLUMNS = [
    "length", "ambiguous_bases", "ambiguous_fraction", "leading_n_run", "trailing_n_run",
    "cds_start", "cds_end", "cds_aa_length", "cds_internal_stop", "cds_complete",
    "aligned_sites", "mismatches", "indel_sites", "divergence",
]


def source_qualifiers(record) -> dict:
    """Pull the source feature's qualifiers into a flat dict of verbatim strings."""
    q: dict = {}
    for feat in record.features:
        if feat.type == "source":
            q = feat.qualifiers
            break
    first = lambda k: (q.get(k) or [""])[0]  # noqa: E731
    return {
        "accession": record.id,
        "organism": first("organism") or record.annotations.get("organism", ""),
        "host": first("host"),
        "geo_loc_name": first("geo_loc_name") or first("country"),
        "collection_date": first("collection_date"),
        "strain": first("strain"),
        "isolate": first("isolate"),
        "serotype": first("serotype"),
        "isolation_source": first("isolation_source"),
        "description": record.description,
    }


def declared_subtype(raw: dict) -> str:
    """The subtype the submitter declared, from serotype or failing that the title."""
    if raw.get("serotype"):
        return raw["serotype"].strip()
    text = f"{raw.get('description', '')} {raw.get('strain', '')}"
    for token in text.replace("(", " ").replace(")", " ").split():
        t = token.strip(",.;")
        if len(t) >= 4 and t[0] in "Hh" and "N" in t.upper()[1:]:
            head, _, tail = t.upper().partition("N")
            if head[1:].isdigit() and tail.isdigit():
                return t.upper()
    return ""


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--genbank", required=True, type=Path)
    ap.add_argument("--reference", required=True, type=Path)
    ap.add_argument("--thresholds", required=True, type=Path)
    ap.add_argument("--vocab-dir", required=True, type=Path)
    ap.add_argument("--outdir", required=True, type=Path)
    args = ap.parse_args()

    args.outdir.mkdir(parents=True, exist_ok=True)
    thresholds = yaml.safe_load(args.thresholds.read_text(encoding="utf-8"))
    vocab = Vocabulary(args.vocab_dir)
    reference = str(next(SeqIO.parse(args.reference, "fasta")).seq).upper()
    aligner = None  # built once inside qc.evaluate on first use

    from h5n1curate.qc import _aligner  # noqa: PLC0415 - reuse one aligner for all records
    aligner = _aligner()

    rows: list[dict] = []
    flag_rows: list[dict] = []
    records = list(SeqIO.parse(args.genbank, "genbank"))
    print(f"curating {len(records)} records against thresholds v{thresholds['version']}")

    for n, rec in enumerate(records, 1):
        raw = source_qualifiers(rec)
        curated = curate_record(raw, vocab)
        subtype = declared_subtype(raw)
        qc = evaluate(str(rec.seq), reference, thresholds, subtype, aligner)

        row = dict(curated.values)
        row["declared_subtype"] = subtype
        row.update({k: qc.metrics[k] for k in METRIC_COLUMNS})
        row["qc_status"] = qc.status
        row["qc_failed_rules"] = ";".join(qc.failed)
        row["qc_warned_rules"] = ";".join(qc.warned)
        row["metadata_flags"] = ";".join(curated.flags)
        rows.append(row)

        for flag in curated.flags:
            flag_rows.append({"accession": row["accession"], "kind": "metadata", "flag": flag})
        for rule in qc.failed:
            flag_rows.append({"accession": row["accession"], "kind": "qc_fail", "flag": rule})
        for rule in qc.warned:
            flag_rows.append({"accession": row["accession"], "kind": "qc_warn", "flag": rule})

        if n % 100 == 0:
            print(f"  {n}/{len(records)}")

    columns = list(rows[0].keys())
    for name, subset in (
        ("curated.tsv", rows),
        ("passed.tsv", [r for r in rows if r["qc_status"] != "fail"]),
    ):
        with (args.outdir / name).open("w", newline="", encoding="utf-8") as fh:
            w = csv.DictWriter(fh, fieldnames=columns, delimiter="\t", extrasaction="ignore")
            w.writeheader()
            w.writerows(subset)
        print(f"wrote {args.outdir / name} ({len(subset)} rows)")

    with (args.outdir / "flags.tsv").open("w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=["accession", "kind", "flag"], delimiter="\t")
        w.writeheader()
        w.writerows(flag_rows)
    print(f"wrote {args.outdir / 'flags.tsv'} ({len(flag_rows)} rows)")

    run = {
        "run_utc": datetime.now(timezone.utc).isoformat(timespec="seconds"),
        "h5n1curate_version": __version__,
        "thresholds_version": thresholds["version"],
        "python": platform.python_version(),
        "biopython": Align.__dict__.get("__version__") or __import__("Bio").__version__,
        "reference": args.reference.name,
        "reference_sha256": sha256_file(args.reference),
        "genbank_sha256": sha256_file(args.genbank),
        "records_in": len(rows),
        "records_passed": sum(1 for r in rows if r["qc_status"] == "pass"),
        "records_warned": sum(1 for r in rows if r["qc_status"] == "warn"),
        "records_failed": sum(1 for r in rows if r["qc_status"] == "fail"),
    }
    (args.outdir / "run.json").write_text(json.dumps(run, indent=2) + "\n", encoding="utf-8")
    print(json.dumps({k: run[k] for k in list(run)[-4:]}, indent=2))


if __name__ == "__main__":
    main()
