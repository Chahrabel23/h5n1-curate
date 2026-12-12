"""Unit tests for metadata harmonisation.

The cases here are the real strings that appear in the benchmark set, not invented ones:
"USA: MN" and "USA: Illinois" both occur, as do "Bos taurus" and "cattle", "Mallard Duck"
and "Anas platyrhynchos", and four different date formats. Each one is a bug that was
found in the data rather than imagined.
"""

from pathlib import Path

import pytest

from h5n1curate.metadata import curate_record, parse_collection_date, parse_geo_loc, parse_host
from h5n1curate.vocab import Vocabulary

VOCAB_DIR = Path(__file__).resolve().parents[1] / "resources" / "vocab"


@pytest.fixture(scope="module")
def vocab():
    return Vocabulary(VOCAB_DIR)


# ---------------------------------------------------------------------------
# Dates
# ---------------------------------------------------------------------------

@pytest.mark.parametrize(
    "raw,iso,precision",
    [
        ("2024-11-21", "2024-11-21", "day"),     # ISO, the majority
        ("06-Dec-2024", "2024-12-06", "day"),    # DD-Mon-YYYY
        ("29-Mar-2024", "2024-03-29", "day"),
        ("Nov-2024", "2024-11", "month"),        # Mon-YYYY, no day
        ("2022-10", "2022-10", "month"),
        ("2006", "2006", "year"),                # year only
        ("", "", "unknown"),
        ("unknown", "", "unknown"),
        ("2024-13-01", "", "unknown"),           # impossible month
        ("Smarch-2024", "", "unknown"),          # unparseable month name
    ],
)
def test_parse_collection_date(raw, iso, precision):
    assert parse_collection_date(raw) == (iso, precision)


def test_month_precision_is_not_padded_to_a_day():
    """A month-precision date must never be silently read as the 1st of the month."""
    iso, precision = parse_collection_date("Nov-2024")
    assert iso == "2024-11"
    assert precision == "month"
    assert not iso.endswith("-01")


def test_date_range_takes_the_earliest_endpoint():
    assert parse_collection_date("2024-01-01/2024-01-31") == ("2024-01-01", "day")


# ---------------------------------------------------------------------------
# Place
# ---------------------------------------------------------------------------

def test_state_abbreviation_and_full_name_agree(vocab):
    """The single most common inconsistency in the set: USA: MN vs USA: Minnesota."""
    a = parse_geo_loc("USA: MN", vocab)
    b = parse_geo_loc("USA: Minnesota", vocab)
    assert a["geo_loc_subdivision"] == b["geo_loc_subdivision"] == "Minnesota"
    assert a["geo_loc_subdivision_iso3166_2"] == b["geo_loc_subdivision_iso3166_2"] == "US-MN"
    assert a["geo_loc_country_iso3166_alpha3"] == "USA"
    # The verbatim value survives, so the mapping stays auditable.
    assert a["geo_loc_verbatim"] == "USA: MN"


def test_country_without_subdivision(vocab):
    out = parse_geo_loc("Indonesia", vocab)
    assert out["geo_loc_country_iso3166_alpha3"] == "IDN"
    assert out["geo_loc_subdivision"] == ""
    assert out["flags"] == []


@pytest.mark.parametrize(
    "raw,iso3,subdivision",
    [
        ("Canada: British_Columbia", "CAN", "British Columbia"),  # underscore
        ("Canada: British Columbia", "CAN", "British Columbia"),  # space
        ("Germany: Germany-SN", "DEU", "Saxony"),                 # vendor-specific code
        ("USA: Oregon, Hillsboro", "USA", "Oregon"),              # city appended
        ("United Kingdom: England", "GBR", "England"),
    ],
)
def test_subdivision_variants(vocab, raw, iso3, subdivision):
    out = parse_geo_loc(raw, vocab)
    assert out["geo_loc_country_iso3166_alpha3"] == iso3
    assert out["geo_loc_subdivision"] == subdivision


def test_unmapped_subdivision_is_flagged_not_guessed(vocab):
    out = parse_geo_loc("USA: Atlantis", vocab)
    assert out["geo_loc_country_iso3166_alpha3"] == "USA"
    assert out["geo_loc_subdivision"] == ""
    assert "geo_subdivision_unmapped" in out["flags"]


def test_explicitly_unknown_subdivision_is_distinguished(vocab):
    """"unk" means the submitter knew it was missing; it is not the same as unmapped."""
    out = parse_geo_loc("USA: unk", vocab)
    assert "geo_subdivision_missing" in out["flags"]


def test_unmapped_country_is_flagged(vocab):
    out = parse_geo_loc("Freedonia: Sylvania", vocab)
    assert out["geo_loc_country_iso3166_alpha3"] == ""
    assert "geo_country_unmapped" in out["flags"]


# ---------------------------------------------------------------------------
# Host
# ---------------------------------------------------------------------------

def test_latin_and_common_name_resolve_to_one_taxon(vocab):
    a = parse_host("Mallard Duck", None, vocab)
    b = parse_host("Anas platyrhynchos", None, vocab)
    assert a["host_scientific_name"] == b["host_scientific_name"] == "Anas platyrhynchos"
    assert a["host_ncbi_taxid"] == b["host_ncbi_taxid"] != ""


def test_cattle_synonyms_resolve_to_one_taxon(vocab):
    for term in ("Bos taurus", "cattle", "dairy cow"):
        out = parse_host(term, None, vocab)
        assert out["host_scientific_name"] == "Bos taurus"
        assert out["host_category"] == "livestock"
        assert out["host_sector"] == "animal"


def test_case_and_whitespace_are_ignored(vocab):
    assert parse_host("  HOMO   SAPIENS ", None, vocab)["host_sector"] == "human"


@pytest.mark.parametrize(
    "term,sector,category",
    [
        ("Homo sapiens", "human", "human"),
        ("chicken", "animal", "poultry"),
        ("cat", "animal", "companion_animal"),
        ("Canada Goose", "animal", "wild_bird"),
        ("Harbor Seal", "animal", "marine_mammal"),
        ("Alectorobius maritimus", "animal", "arthropod"),
        ("Environmental", "environmental", "environmental"),
    ],
)
def test_sector_assignment(vocab, term, sector, category):
    out = parse_host(term, None, vocab)
    assert (out["host_sector"], out["host_category"]) == (sector, category)


def test_blank_and_U_both_mean_unknown(vocab):
    for term in ("", "U"):
        out = parse_host(term, None, vocab)
        assert out["host_sector"] == "unknown"
        assert "host_missing" in out["flags"]


def test_environmental_sector_recovered_from_isolation_source(vocab):
    """A blank host with a wastewater source belongs to the environmental sector.

    Dropping these to "unknown" would discard exactly the records that make the set
    worth assembling for One Health comparison.
    """
    out = parse_host("", "LBM-Waste water", vocab)
    assert out["host_sector"] == "environmental"
    assert "host_inferred_from_isolation_source" in out["flags"]


def test_unknown_host_is_flagged_not_invented(vocab):
    out = parse_host("Pseudogriffin rex", None, vocab)
    assert out["host_scientific_name"] == ""
    assert "host_unmapped" in out["flags"]


# ---------------------------------------------------------------------------
# Whole record
# ---------------------------------------------------------------------------

def test_curate_record_keeps_verbatim_alongside_normalised(vocab):
    raw = {
        "accession": "TEST001.1",
        "host": "cattle",
        "geo_loc_name": "USA: MN",
        "collection_date": "06-Dec-2024",
        "strain": "A/dairy cattle/Minnesota/test/2024",
        "serotype": "H5N1",
        "isolation_source": "Milk, Bulk",
    }
    rec = curate_record(raw, vocab)
    v = rec.values
    assert v["host_verbatim"] == "cattle"
    assert v["host_scientific_name"] == "Bos taurus"
    assert v["geo_loc_verbatim"] == "USA: MN"
    assert v["geo_loc_subdivision"] == "Minnesota"
    assert v["sample_collection_date_verbatim"] == "06-Dec-2024"
    assert v["sample_collection_date"] == "2024-12-06"
    assert v["anatomical_material"] == "Milk, Bulk"
    assert rec.flags == []


def test_year_only_date_is_flagged(vocab):
    rec = curate_record({"accession": "T2", "collection_date": "2006", "host": "chicken",
                         "geo_loc_name": "China"}, vocab)
    assert "collection_date_year_only" in rec.flags


def test_vocabulary_has_no_duplicate_keys():
    """Loaded as a dict, a duplicated verbatim term would silently shadow the earlier row."""
    import csv

    for name, key in (
        ("host.tsv", lambda r: r["host_verbatim"]),
        ("country.tsv", lambda r: r["country_verbatim"]),
        ("subdivision.tsv", lambda r: (r["country_iso3166_alpha3"], r["subdivision_verbatim"])),
    ):
        with (VOCAB_DIR / name).open(newline="", encoding="utf-8") as fh:
            keys = [key(r) for r in csv.DictReader(fh, delimiter="\t")]
        assert len(keys) == len(set(keys)), f"duplicate keys in {name}"
