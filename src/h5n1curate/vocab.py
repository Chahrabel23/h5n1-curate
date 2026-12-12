"""Controlled vocabularies, loaded from TSV.

The vocabularies are data files, not code, so a curator can add a host or a province
without touching Python and the change shows up as a reviewable diff in version control.
Lookups are on a normalised key (casefolded, whitespace collapsed) because the same term
arrives from GenBank as "Mallard Duck", "mallard duck" and "Mallard  Duck".
"""

from __future__ import annotations

import csv
import re
from dataclasses import dataclass
from pathlib import Path

_WS = re.compile(r"[\s_]+")


def norm_key(value: str | None) -> str:
    """Normalise a free-text term to its lookup key.

    Underscores collapse to spaces along with whitespace: GenBank carries both
    "Canada: British Columbia" and "Canada: British_Columbia" for the same province,
    and they have to land on the same key.
    """
    if value is None:
        return ""
    return _WS.sub(" ", str(value).strip()).casefold()


@dataclass(frozen=True)
class HostTerm:
    scientific_name: str
    common_name: str
    ncbi_taxid: str
    category: str
    sector: str


@dataclass(frozen=True)
class CountryTerm:
    name: str
    iso3: str


@dataclass(frozen=True)
class SubdivisionTerm:
    name: str
    iso3166_2: str


def _rows(path: Path):
    with path.open(newline="", encoding="utf-8") as fh:
        yield from csv.DictReader(fh, delimiter="\t")


class Vocabulary:
    """All three vocabularies, loaded once."""

    def __init__(self, vocab_dir: str | Path):
        self.dir = Path(vocab_dir)
        self.hosts: dict[str, HostTerm] = {}
        self.countries: dict[str, CountryTerm] = {}
        self.subdivisions: dict[tuple[str, str], SubdivisionTerm] = {}
        self._load()

    def _load(self) -> None:
        for r in _rows(self.dir / "host.tsv"):
            self.hosts[norm_key(r["host_verbatim"])] = HostTerm(
                scientific_name=r["host_scientific_name"].strip(),
                common_name=r["host_common_name"].strip(),
                ncbi_taxid=r["host_ncbi_taxid"].strip(),
                category=r["host_category"].strip(),
                sector=r["sector"].strip(),
            )
        for r in _rows(self.dir / "country.tsv"):
            self.countries[norm_key(r["country_verbatim"])] = CountryTerm(
                name=r["country_name"].strip(),
                iso3=r["country_iso3166_alpha3"].strip(),
            )
        for r in _rows(self.dir / "subdivision.tsv"):
            key = (r["country_iso3166_alpha3"].strip(), norm_key(r["subdivision_verbatim"]))
            self.subdivisions[key] = SubdivisionTerm(
                name=r["subdivision_name"].strip(),
                iso3166_2=r["subdivision_iso3166_2"].strip(),
            )

    def host(self, verbatim: str | None) -> HostTerm | None:
        return self.hosts.get(norm_key(verbatim))

    def country(self, verbatim: str | None) -> CountryTerm | None:
        return self.countries.get(norm_key(verbatim))

    def subdivision(self, iso3: str, verbatim: str | None) -> SubdivisionTerm | None:
        return self.subdivisions.get((iso3, norm_key(verbatim)))

    def __repr__(self) -> str:  # pragma: no cover
        return (
            f"<Vocabulary hosts={len(self.hosts)} countries={len(self.countries)} "
            f"subdivisions={len(self.subdivisions)}>"
        )
