#!/usr/bin/env python3
"""Write the curation report: one HTML page and the summary tables behind it.

The report answers the three questions a curator asks of a batch: what came in, what was
dropped and why, and where the metadata is too thin to use. Every count links back to
flags.tsv, so a number on the page can always be resolved to a list of accessions.
"""

from __future__ import annotations

import argparse
import csv
import html
import json
from collections import Counter
from pathlib import Path

import yaml

SECTOR_ORDER = ["human", "animal", "environmental", "unknown"]


def read_tsv(path: Path) -> list[dict]:
    with path.open(newline="", encoding="utf-8") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def table(headers: list[str], rows: list[list[str]], cls: str = "") -> str:
    th = "".join(f"<th>{html.escape(h)}</th>" for h in headers)
    trs = "".join(
        "<tr>" + "".join(f"<td>{html.escape(str(c))}</td>" for c in r) + "</tr>" for r in rows
    )
    return f'<table class="{cls}"><thead><tr>{th}</tr></thead><tbody>{trs}</tbody></table>'


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--curated", required=True, type=Path)
    ap.add_argument("--flags", required=True, type=Path)
    ap.add_argument("--run", required=True, type=Path)
    ap.add_argument("--thresholds", required=True, type=Path)
    ap.add_argument("--out-html", required=True, type=Path)
    ap.add_argument("--out-summary", required=True, type=Path)
    args = ap.parse_args()

    rows = read_tsv(args.curated)
    flags = read_tsv(args.flags)
    run = json.loads(args.run.read_text(encoding="utf-8"))
    thresholds = yaml.safe_load(args.thresholds.read_text(encoding="utf-8"))

    status = Counter(r["qc_status"] for r in rows)
    sectors = Counter(r["host_sector"] or "unknown" for r in rows)
    categories = Counter(r["host_category"] or "unknown" for r in rows)
    countries = Counter(r["geo_loc_country"] or "(unmapped)" for r in rows)
    precision = Counter(r["sample_collection_date_precision"] for r in rows)
    flag_counts = Counter((f["kind"], f["flag"]) for f in flags)

    # Sector x status, the view that matters for a One Health set: a pipeline that drops
    # most of one sector is biased even when its overall pass rate looks healthy.
    cross = {s: Counter() for s in SECTOR_ORDER}
    for r in rows:
        cross.setdefault(r["host_sector"] or "unknown", Counter())[r["qc_status"]] += 1

    required = thresholds["metadata_rules"]["required_fields"]
    incomplete = [
        r for r in rows if any(not r.get(f) or r.get(f) == "unknown" for f in required)
    ]

    summary = {
        "thresholds_version": run["thresholds_version"],
        "records_in": run["records_in"],
        "status": dict(status),
        "sectors": dict(sectors),
        "host_categories": dict(categories),
        "date_precision": dict(precision),
        "countries": dict(countries),
        "metadata_incomplete": len(incomplete),
        "flags": {f"{k[0]}:{k[1]}": v for k, v in sorted(flag_counts.items())},
    }
    args.out_summary.write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")

    pass_pct = 100 * (status["pass"] + status["warn"]) / max(len(rows), 1)
    worst = sorted(rows, key=lambda r: -float(r["divergence"]))[:8]

    doc = f"""<!DOCTYPE html>
<html lang="en"><head><meta charset="utf-8">
<title>H5N1 HA curation report</title>
<style>
 :root {{ --ink:#1b1f24; --mut:#6b7280; --line:#e5e7eb; --ok:#15803d; --warn:#b45309; --bad:#b91c1c; }}
 body {{ font:14px/1.55 -apple-system,BlinkMacSystemFont,"Segoe UI",Roboto,sans-serif;
         color:var(--ink); max-width:1000px; margin:2.5rem auto; padding:0 1.5rem; }}
 h1 {{ font-size:1.5rem; margin:0 0 .25rem; }}
 h2 {{ font-size:.78rem; text-transform:uppercase; letter-spacing:.09em; color:var(--mut);
       border-bottom:1px solid var(--line); padding-bottom:.4rem; margin:2.4rem 0 .9rem; }}
 .sub {{ color:var(--mut); margin:0 0 2rem; }}
 .cards {{ display:flex; gap:1rem; flex-wrap:wrap; }}
 .card {{ border:1px solid var(--line); padding:.85rem 1.1rem; min-width:112px; }}
 .card b {{ display:block; font-size:1.6rem; font-weight:600; }}
 .card span {{ font-size:.72rem; text-transform:uppercase; letter-spacing:.07em; color:var(--mut); }}
 table {{ border-collapse:collapse; width:100%; font-size:13px; margin:.3rem 0 1rem; }}
 th,td {{ text-align:left; padding:.4rem .7rem; border-bottom:1px solid var(--line); }}
 th {{ font-size:.7rem; text-transform:uppercase; letter-spacing:.06em; color:var(--mut); font-weight:600; }}
 td:nth-child(n+2) {{ font-variant-numeric:tabular-nums; }}
 code {{ background:#f6f7f9; padding:.08rem .3rem; font-size:12px; }}
 .note {{ color:var(--mut); font-size:12.5px; }}
 footer {{ margin-top:3rem; padding-top:1rem; border-top:1px solid var(--line);
           color:var(--mut); font-size:12px; }}
</style></head><body>

<h1>H5N1 HA curation report</h1>
<p class="sub">{run["records_in"]} records &middot; thresholds v{run["thresholds_version"]}
 &middot; {run["run_utc"]}</p>

<div class="cards">
 <div class="card"><b style="color:var(--ok)">{status["pass"]}</b><span>pass</span></div>
 <div class="card"><b style="color:var(--warn)">{status["warn"]}</b><span>warn</span></div>
 <div class="card"><b style="color:var(--bad)">{status["fail"]}</b><span>fail</span></div>
 <div class="card"><b>{pass_pct:.0f}%</b><span>usable</span></div>
 <div class="card"><b>{len(incomplete)}</b><span>thin metadata</span></div>
</div>

<h2>By One Health sector</h2>
{table(["Sector", "Pass", "Warn", "Fail", "Total"],
       [[s, cross[s]["pass"], cross[s]["warn"], cross[s]["fail"], sum(cross[s].values())]
        for s in SECTOR_ORDER if sum(cross[s].values())])}
<p class="note">A set assembled for cross-sector comparison is only as good as its weakest
 sector. This table is here so an uneven pass rate is visible rather than buried in an
 overall percentage.</p>

<h2>Host category</h2>
{table(["Category", "Records"], [[k, v] for k, v in categories.most_common()])}

<h2>Why records were flagged</h2>
{table(["Kind", "Rule or flag", "Records"],
       [[k[0], k[1], v] for k, v in sorted(flag_counts.items(), key=lambda x: (-x[1], x[0]))])}

<h2>Collection-date precision</h2>
{table(["Precision", "Records"],
       [[k, precision[k]] for k in ["day", "month", "year", "unknown"] if precision[k]])}
<p class="note">Anything coarser than a day cannot carry a time-resolved tree. Reported
 rather than discarded: for an under-sampled host or country these are often the only
 records available.</p>

<h2>Country</h2>
{table(["Country", "Records"], [[k, v] for k, v in countries.most_common(15)])}

<h2>Most divergent from reference</h2>
{table(["Accession", "Declared subtype", "Divergence", "Status", "Rules"],
       [[r["accession"], r["declared_subtype"] or "(none)", f'{float(r["divergence"]):.3f}',
         r["qc_status"], (r["qc_failed_rules"] + " " + r["qc_warned_rules"]).strip()]
        for r in worst])}
<p class="note">Divergence is measured against <code>{run["reference"]}</code>
 (A/goose/Guangdong/1/1996). Contemporary clade 2.3.4.4b sequences sit near 11-14%.
 Records well above that are usually a different subtype that the search query returned
 and the subtype annotation did not always declare.</p>

<footer>
 h5n1curate {run["h5n1curate_version"]} &middot; Python {run["python"]} &middot;
 Biopython {run["biopython"]}<br>
 GenBank SHA-256 <code>{run["genbank_sha256"][:16]}</code> &middot;
 reference SHA-256 <code>{run["reference_sha256"][:16]}</code><br>
 Counts on this page are reproducible from <code>flags.tsv</code> and
 <code>curated.tsv</code>.
</footer>
</body></html>
"""
    args.out_html.write_text(doc, encoding="utf-8")
    print(f"wrote {args.out_html} and {args.out_summary}")
    print(f"  pass {status['pass']}  warn {status['warn']}  fail {status['fail']}")


if __name__ == "__main__":
    main()
