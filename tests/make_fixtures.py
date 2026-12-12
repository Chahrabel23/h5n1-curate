#!/usr/bin/env python3
"""Regenerate the frozen QC expectations from the current benchmark set and thresholds.

Run this deliberately, after changing a threshold or the accession list, and review the
diff before committing: the diff is the record of what the change did to the verdicts.
"""
import csv
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
FIXTURES = Path(__file__).parent / "fixtures"
FIXTURES.mkdir(exist_ok=True)

import yaml  # noqa: E402

thresholds = yaml.safe_load((ROOT / "config" / "qc_thresholds.yaml").read_text())
curated = ROOT / "results" / "curated.tsv"
if not curated.exists():
    sys.exit("run the pipeline first: snakemake -c1")

with curated.open(newline="", encoding="utf-8") as fh:
    rows = sorted(csv.DictReader(fh, delimiter="\t"), key=lambda r: r["accession"])

cols = ["accession", "declared_subtype", "length", "ambiguous_fraction", "divergence",
        "cds_complete", "host_sector", "sample_collection_date_precision",
        "qc_status", "qc_failed_rules", "qc_warned_rules", "metadata_flags"]
with (FIXTURES / "expected_qc.tsv").open("w", newline="", encoding="utf-8") as fh:
    w = csv.DictWriter(fh, fieldnames=cols, delimiter="\t", extrasaction="ignore")
    w.writeheader()
    w.writerows(rows)

(FIXTURES / "thresholds_version.txt").write_text(thresholds["version"] + "\n")
print(f"wrote {len(rows)} expectations under thresholds v{thresholds['version']}")
