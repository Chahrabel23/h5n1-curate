"""Harmonise GenBank source metadata into the curated schema.

Three fields carry almost all of the inconsistency in public avian influenza records:

  host          "Bos taurus" and "cattle" are the same animal; "Mallard Duck" and
                "Anas platyrhynchos" are the same bird; "" and "U" both mean nobody
                recorded it.
  geo_loc_name  "USA: MN" and "USA: Minnesota" are the same state, written two ways.
  collection_date  arrives as 2024-11-21, Nov-2024, 06-Dec-2024 or 2024.

Each field is handled the same way: keep the verbatim value, add normalised columns next
to it, and raise a flag when the value could not be resolved. Nothing is overwritten and
nothing is silently guessed, so a curator can always see what the submitter wrote and
decide whether the mapping was right.
"""

from __future__ import annotations

import re
from dataclasses import dataclass, field

from .vocab import Vocabulary, norm_key

# ---------------------------------------------------------------------------
# Dates
# ---------------------------------------------------------------------------

_MONTHS = {
    "jan": 1, "feb": 2, "mar": 3, "apr": 4, "may": 5, "jun": 6,
    "jul": 7, "aug": 8, "sep": 9, "oct": 10, "nov": 11, "dec": 12,
}

_ISO_DAY = re.compile(r"^(\d{4})-(\d{2})-(\d{2})$")
_ISO_MONTH = re.compile(r"^(\d{4})-(\d{2})$")
_YEAR = re.compile(r"^(\d{4})$")
_DMY = re.compile(r"^(\d{1,2})-([A-Za-z]{3})-(\d{4})$")
_MY = re.compile(r"^([A-Za-z]{3})-(\d{4})$")
_SLASH_RANGE = re.compile(r"^(.+?)/(.+)$")  # GenBank writes uncertainty as a range


def parse_collection_date(verbatim: str | None) -> tuple[str, str]:
    """Return (ISO 8601 date, precision).

    precision is one of day, month, year, unknown. A truncated ISO string is emitted
    rather than a padded one, so 2024-11 stays 2024-11 and is never silently read as the
    1st of November. A date range is reduced to its earliest endpoint and reported at the
    precision of that endpoint.
    """
    raw = (verbatim or "").strip()
    if not raw or raw.lower() in {"unknown", "unk", "missing", "na", "n/a", "not applicable"}:
        return "", "unknown"

    m = _SLASH_RANGE.match(raw)
    if m:
        start, _end = m.group(1).strip(), m.group(2).strip()
        return parse_collection_date(start)

    if m := _ISO_DAY.match(raw):
        y, mo, d = (int(x) for x in m.groups())
        if 1 <= mo <= 12 and 1 <= d <= 31:
            return f"{y:04d}-{mo:02d}-{d:02d}", "day"
        return "", "unknown"

    if m := _ISO_MONTH.match(raw):
        y, mo = int(m.group(1)), int(m.group(2))
        if 1 <= mo <= 12:
            return f"{y:04d}-{mo:02d}", "month"
        return "", "unknown"

    if m := _YEAR.match(raw):
        return f"{int(m.group(1)):04d}", "year"

    if m := _DMY.match(raw):
        d, mon, y = int(m.group(1)), _MONTHS.get(m.group(2).lower()), int(m.group(3))
        if mon and 1 <= d <= 31:
            return f"{y:04d}-{mon:02d}-{d:02d}", "day"
        return "", "unknown"

    if m := _MY.match(raw):
        mon, y = _MONTHS.get(m.group(1).lower()), int(m.group(2))
        if mon:
            return f"{y:04d}-{mon:02d}", "month"
        return "", "unknown"

    return "", "unknown"


# ---------------------------------------------------------------------------
# Place
# ---------------------------------------------------------------------------

def parse_geo_loc(verbatim: str | None, vocab: Vocabulary) -> dict:
    """Split a GenBank geo_loc_name into country and first-level subdivision.

    GenBank's convention is "Country: region, finer region", but submitters use both
    orders, so every comma-separated token is tested against the subdivision vocabulary
    for that country and the first match wins. When no token matches, the subdivision is
    left empty and the record is flagged rather than assigned a guess.
    """
    out = {
        "geo_loc_verbatim": (verbatim or "").strip(),
        "geo_loc_country": "",
        "geo_loc_country_iso3166_alpha3": "",
        "geo_loc_subdivision": "",
        "geo_loc_subdivision_iso3166_2": "",
        "geo_loc_remainder": "",
        "flags": [],
    }
    raw = out["geo_loc_verbatim"]
    if not raw:
        out["flags"].append("geo_missing")
        return out

    country_part, _, rest = raw.partition(":")
    term = vocab.country(country_part)
    if term is None:
        out["flags"].append("geo_country_unmapped")
        return out
    out["geo_loc_country"] = term.name
    out["geo_loc_country_iso3166_alpha3"] = term.iso3

    rest = rest.strip()
    if not rest:
        return out
    out["geo_loc_remainder"] = rest

    tokens = [t.strip() for t in rest.split(",") if t.strip()]
    for tok in tokens:
        sub = vocab.subdivision(term.iso3, tok)
        if sub is not None:
            out["geo_loc_subdivision"] = sub.name
            out["geo_loc_subdivision_iso3166_2"] = sub.iso3166_2
            return out

    if norm_key(rest) in {"unk", "unknown", "na", "n/a"}:
        out["flags"].append("geo_subdivision_missing")
    else:
        out["flags"].append("geo_subdivision_unmapped")
    return out


# ---------------------------------------------------------------------------
# Host
# ---------------------------------------------------------------------------

_ENV_SOURCE = re.compile(
    r"waste\s*water|wastewater|sewage|water|environmental|soil|slurry|litter|dust|air\b",
    re.I,
)


def parse_host(verbatim: str | None, isolation_source: str | None, vocab: Vocabulary) -> dict:
    """Resolve a host string to a taxon, a host category and a One Health sector.

    Where the host is absent, isolation_source is consulted before giving up: a record
    with no host but an isolation_source of "LBM-Waste water" belongs to the environmental
    sector, and losing it to "unknown" would drop exactly the records that make a One
    Health dataset worth assembling.
    """
    out = {
        "host_verbatim": (verbatim or "").strip(),
        "host_scientific_name": "",
        "host_common_name": "",
        "host_ncbi_taxid": "",
        "host_category": "unknown",
        "host_sector": "unknown",
        "flags": [],
    }
    term = vocab.host(out["host_verbatim"])
    if term is not None and term.sector != "unknown":
        out.update(
            host_scientific_name=term.scientific_name,
            host_common_name=term.common_name,
            host_ncbi_taxid=term.ncbi_taxid,
            host_category=term.category,
            host_sector=term.sector,
        )
        return out

    # The host is absent or carries a placeholder such as "U". Before settling for
    # unknown, try isolation_source: a record with no host but a source of
    # "LBM-Waste water" is an environmental sample, and losing it to unknown would
    # discard exactly the records that make a One Health set worth assembling.
    source = (isolation_source or "").strip()
    if source and _ENV_SOURCE.search(source):
        out.update(host_category="environmental", host_sector="environmental")
        out["flags"].append("host_inferred_from_isolation_source")
        return out

    out["flags"].append("host_missing" if term is not None else "host_unmapped")
    return out


# ---------------------------------------------------------------------------
# Whole record
# ---------------------------------------------------------------------------

@dataclass
class CuratedRecord:
    values: dict = field(default_factory=dict)
    flags: list[str] = field(default_factory=list)


def curate_record(raw: dict, vocab: Vocabulary) -> CuratedRecord:
    """Harmonise one GenBank source record. `raw` holds the verbatim qualifiers."""
    host = parse_host(raw.get("host"), raw.get("isolation_source"), vocab)
    geo = parse_geo_loc(raw.get("geo_loc_name"), vocab)
    date_iso, date_precision = parse_collection_date(raw.get("collection_date"))

    flags = list(host.pop("flags")) + list(geo.pop("flags"))
    if date_precision == "unknown":
        flags.append("collection_date_unparsed" if raw.get("collection_date") else "collection_date_missing")
    elif date_precision == "year":
        flags.append("collection_date_year_only")

    values = {
        "accession": raw.get("accession", ""),
        "isolate": (raw.get("strain") or raw.get("isolate") or "").strip(),
        "organism": (raw.get("organism") or "").strip(),
        "serotype": (raw.get("serotype") or "").strip(),
        **host,
        **geo,
        "sample_collection_date_verbatim": (raw.get("collection_date") or "").strip(),
        "sample_collection_date": date_iso,
        "sample_collection_date_precision": date_precision,
        "anatomical_material": (raw.get("isolation_source") or "").strip(),
    }
    return CuratedRecord(values=values, flags=flags)
