"""Unit tests for sequence QC, plus the regression test that pins the thresholds.

test_frozen_expectations is the one that matters. It replays the whole benchmark set
through the pipeline and compares every verdict against tests/fixtures/expected_qc.tsv.
Editing a threshold in config/qc_thresholds.yaml without regenerating that fixture breaks
the test, which is the point: a QC threshold should not be able to move quietly.
"""

import csv
from pathlib import Path

import pytest
import yaml
from Bio import SeqIO

from h5n1curate.qc import ambiguity, cds_check, divergence, evaluate, terminal_n_runs

ROOT = Path(__file__).resolve().parents[1]
FIXTURES = Path(__file__).parent / "fixtures"
THRESHOLDS = yaml.safe_load((ROOT / "config" / "qc_thresholds.yaml").read_text())
REFERENCE = str(next(SeqIO.parse(ROOT / "resources" / "reference" / "NC_007362.1.fasta",
                                 "fasta")).seq).upper()


# ---------------------------------------------------------------------------
# Metrics
# ---------------------------------------------------------------------------

def test_ambiguity_counts_every_non_acgt_base():
    assert ambiguity("ACGT") == (0, 0.0)
    assert ambiguity("ACGTN") == (1, 0.2)
    # Real records use the full IUPAC set, not only N.
    n, frac = ambiguity("ACGTRYSWKM")
    assert n == 6
    assert frac == 0.6


def test_ambiguity_is_case_insensitive():
    assert ambiguity("acgtn")[0] == 1


def test_terminal_n_runs():
    assert terminal_n_runs("NNNACGTNN") == (3, 2)
    assert terminal_n_runs("ACGT") == (0, 0)
    assert terminal_n_runs("NNNN") == (4, 4)


def test_internal_ns_are_not_counted_as_terminal():
    assert terminal_n_runs("ACNNNNGT") == (0, 0)


def test_cds_check_accepts_a_clean_orf():
    # The reference's own CDS must pass against itself.
    out = cds_check(REFERENCE, 568)
    assert out["cds_complete"] is True
    assert out["cds_internal_stop"] is False


def test_cds_check_rejects_an_internal_stop():
    seq = "ATG" + "AAA" * 10 + "TAA" + "AAA" * 10 + "TAG"
    out = cds_check(seq, 568)
    assert out["cds_complete"] is False


def test_divergence_of_a_sequence_against_itself_is_zero():
    out = divergence(REFERENCE, REFERENCE)
    assert out["divergence"] == 0.0
    assert out["mismatches"] == 0


def test_ambiguous_positions_are_excluded_from_divergence():
    """Masking a base must not register as a mismatch, or N-rich records look divergent."""
    masked = REFERENCE[:500] + "N" * 100 + REFERENCE[600:]
    out = divergence(masked, REFERENCE)
    assert out["mismatches"] == 0
    assert out["aligned_sites"] == len(REFERENCE) - 100


def test_end_trimming_does_not_inflate_divergence():
    """Free end gaps: a trimmed submission is short, not divergent."""
    trimmed = REFERENCE[40:-40]
    out = divergence(trimmed, REFERENCE)
    assert out["divergence"] == 0.0


# ---------------------------------------------------------------------------
# Verdicts
# ---------------------------------------------------------------------------

def test_reference_passes_its_own_thresholds():
    res = evaluate(REFERENCE, REFERENCE, THRESHOLDS, "H5N1")
    assert res.status == "pass", res.warned + res.failed


def test_short_record_fails_on_length():
    res = evaluate(REFERENCE[:900], REFERENCE, THRESHOLDS, "H5N1")
    assert "length_min" in res.failed
    assert res.status == "fail"


def test_heavily_ambiguous_record_fails():
    seq = REFERENCE[:1000] + "N" * 700
    res = evaluate(seq, REFERENCE, THRESHOLDS, "H5N1")
    assert "ambiguous_fraction_fail" in res.failed


def test_lightly_ambiguous_record_warns_but_survives():
    # 10 N in ~1760 nt is 0.57%: over the warn threshold, under the fail threshold.
    seq = REFERENCE[:800] + "N" * 10 + REFERENCE[810:]
    res = evaluate(seq, REFERENCE, THRESHOLDS, "H5N1")
    assert "ambiguous_fraction_warn" in res.warned
    assert res.status == "warn"


def test_declared_subtype_mismatch_warns():
    res = evaluate(REFERENCE, REFERENCE, THRESHOLDS, "H9N2")
    assert "subtype_declared" in res.warned


def test_every_rule_in_the_config_can_fire():
    """No rule should sit in the config unreachable by the code that reads it."""
    import inspect

    from h5n1curate import qc

    src = inspect.getsource(qc.evaluate)
    for rule in THRESHOLDS["rules"]:
        assert f'"{rule}"' in src, f"rule {rule} is declared but never applied"


def test_thresholds_file_is_internally_consistent():
    r = THRESHOLDS["rules"]
    assert r["length_min"]["value"] < r["length_max"]["value"]
    assert r["ambiguous_fraction_warn"]["value"] < r["ambiguous_fraction_fail"]["value"]
    assert (r["divergence_from_reference_warn"]["value"]
            < r["divergence_from_reference_fail"]["value"])
    for name, rule in r.items():
        assert rule["severity"] in ("warn", "fail"), name
        assert rule.get("rationale", "").strip(), f"{name} has no rationale"


# ---------------------------------------------------------------------------
# Regression against the frozen benchmark
# ---------------------------------------------------------------------------

@pytest.mark.skipif(not (FIXTURES / "expected_qc.tsv").exists(),
                    reason="fixture not generated; run tests/make_fixtures.py")
def test_frozen_expectations():
    """Replay the benchmark set and compare every verdict against the frozen fixture."""
    gb = ROOT / "data" / "h5n1_ha.gb"
    if not gb.exists():
        pytest.skip("data/h5n1_ha.gb not fetched; run `snakemake -c1 fetch`")

    with (FIXTURES / "expected_qc.tsv").open(newline="", encoding="utf-8") as fh:
        expected = {r["accession"]: r for r in csv.DictReader(fh, delimiter="\t")}

    from h5n1curate.qc import _aligner
    aligner = _aligner()

    import sys
    sys.path.insert(0, str(ROOT / "workflow" / "scripts"))
    from curate import declared_subtype, source_qualifiers  # noqa: PLC0415

    seen = 0
    for rec in SeqIO.parse(gb, "genbank"):
        exp = expected.get(rec.id)
        if exp is None:
            pytest.fail(f"{rec.id} is in the data but not in the fixture")
        raw = source_qualifiers(rec)
        res = evaluate(str(rec.seq), REFERENCE, THRESHOLDS, declared_subtype(raw), aligner)
        assert res.status == exp["qc_status"], (
            f"{rec.id}: status {res.status}, fixture says {exp['qc_status']}"
        )
        assert ";".join(res.failed) == exp["qc_failed_rules"], rec.id
        assert ";".join(res.warned) == exp["qc_warned_rules"], rec.id
        seen += 1

    assert seen == len(expected), f"replayed {seen} records, fixture has {len(expected)}"


@pytest.mark.skipif(not (FIXTURES / "expected_qc.tsv").exists(), reason="fixture not generated")
def test_fixture_matches_threshold_version():
    """The fixture records which threshold version produced it; they must agree."""
    stamp = (FIXTURES / "thresholds_version.txt").read_text().strip()
    assert stamp == THRESHOLDS["version"], (
        f"fixture was generated under thresholds v{stamp}, config is v{THRESHOLDS['version']}. "
        "Regenerate with tests/make_fixtures.py and review the diff."
    )
