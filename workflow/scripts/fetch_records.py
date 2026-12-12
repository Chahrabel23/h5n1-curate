#!/usr/bin/env python3
"""Fetch the pinned accessions from NCBI Nucleotide and record what was retrieved.

The accession list is fixed in resources/accessions.txt, so the download is reproducible:
the same list yields the same records, and the manifest written beside the GenBank file
carries a SHA-256 of the retrieved bytes. If NCBI ever revises a record, the checksum
changes and the next run says so instead of quietly analysing different data.
"""

from __future__ import annotations

import argparse
import hashlib
import json
import sys
import time
import urllib.parse
import urllib.request
from datetime import datetime, timezone
from pathlib import Path

EUTILS = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/"
BATCH = 100


def read_accessions(path: Path) -> list[str]:
    accs = []
    for line in path.read_text(encoding="utf-8").splitlines():
        line = line.split("#", 1)[0].strip()
        if line:
            accs.append(line)
    if len(set(accs)) != len(accs):
        dupes = {a for a in accs if accs.count(a) > 1}
        sys.exit(f"duplicate accessions in {path}: {sorted(dupes)}")
    return accs


def efetch(ids: list[str], rettype: str, api_key: str | None, retries: int = 4) -> str:
    params = {"db": "nuccore", "rettype": rettype, "retmode": "text", "id": ",".join(ids)}
    if api_key:
        params["api_key"] = api_key
    url = EUTILS + "efetch.fcgi?" + urllib.parse.urlencode(params)
    delay = 2.0
    for attempt in range(retries):
        try:
            with urllib.request.urlopen(url, timeout=180) as resp:
                return resp.read().decode("utf-8", errors="replace")
        except Exception as exc:  # noqa: BLE001 - transient HTTP/429 handling
            if attempt == retries - 1:
                raise
            print(f"  efetch retry {attempt + 1}: {exc}", file=sys.stderr)
            time.sleep(delay)
            delay *= 2
    raise RuntimeError("unreachable")


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--accessions", required=True, type=Path)
    ap.add_argument("--out-genbank", required=True, type=Path)
    ap.add_argument("--out-manifest", required=True, type=Path)
    ap.add_argument("--api-key", default=None, help="NCBI API key; raises the rate limit")
    args = ap.parse_args()

    accs = read_accessions(args.accessions)
    print(f"fetching {len(accs)} pinned accessions in batches of {BATCH}")

    chunks = []
    for i in range(0, len(accs), BATCH):
        batch = accs[i : i + BATCH]
        chunks.append(efetch(batch, "gb", args.api_key))
        print(f"  {min(i + BATCH, len(accs))}/{len(accs)}")
        time.sleep(0.4 if args.api_key else 0.75)

    text = "".join(chunks)
    args.out_genbank.parent.mkdir(parents=True, exist_ok=True)
    args.out_genbank.write_text(text, encoding="utf-8")

    retrieved = text.count("\nLOCUS       ") + text.startswith("LOCUS       ")
    manifest = {
        "retrieved_utc": datetime.now(timezone.utc).isoformat(timespec="seconds"),
        "source": "NCBI Nucleotide (E-utilities efetch)",
        "accessions_requested": len(accs),
        "records_retrieved": retrieved,
        "genbank_sha256": hashlib.sha256(text.encode("utf-8")).hexdigest(),
        "genbank_bytes": len(text.encode("utf-8")),
        "accessions_sha256": hashlib.sha256(
            "\n".join(accs).encode("utf-8")
        ).hexdigest(),
    }
    args.out_manifest.write_text(json.dumps(manifest, indent=2) + "\n", encoding="utf-8")

    print(f"wrote {args.out_genbank} ({retrieved} records)")
    if retrieved != len(accs):
        print(
            f"WARNING: requested {len(accs)} accessions, retrieved {retrieved}. "
            "A record may have been suppressed or replaced upstream.",
            file=sys.stderr,
        )


if __name__ == "__main__":
    main()
