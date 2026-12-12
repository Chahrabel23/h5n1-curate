"""Sequence QC for influenza A HA (segment 4) nucleotide records.

Every metric is computed per record and compared against config/qc_thresholds.yaml, so
the thresholds live in one versioned file and this module only measures. A record ends up
with a status of pass, warn or fail, plus the list of rules it tripped: a curator needs to
know which rule fired, not only that something did.
"""

from __future__ import annotations

import re
from dataclasses import dataclass, field

from Bio import Align
from Bio.Seq import Seq

AMBIGUOUS = re.compile(r"[^ACGT]")


# ---------------------------------------------------------------------------
# Metrics
# ---------------------------------------------------------------------------

def ambiguity(seq: str) -> tuple[int, float]:
    """Count of non-ACGT bases and its fraction of the record."""
    s = seq.upper()
    if not s:
        return 0, 0.0
    n = len(AMBIGUOUS.findall(s))
    return n, n / len(s)


def terminal_n_runs(seq: str) -> tuple[int, int]:
    """Length of the leading and trailing runs of N."""
    s = seq.upper()
    lead = len(s) - len(s.lstrip("N"))
    trail = len(s) - len(s.rstrip("N"))
    return lead, trail


def longest_orf(seq: str) -> tuple[int, int, str]:
    """Longest ATG-initiated ORF with a clean stop, as (start, end, protein).

    Searched on the forward strand only: segment 4 records are deposited in coding
    orientation, and a record that needs reverse-complementing is itself a finding worth
    flagging rather than quietly fixing.
    """
    s = str(seq).upper().replace("-", "")
    best = (0, 0, "")
    for frame in range(3):
        i = frame
        while i < len(s) - 2:
            if s[i : i + 3] == "ATG":
                j = i
                while j < len(s) - 2:
                    codon = s[j : j + 3]
                    if codon in ("TAA", "TAG", "TGA"):
                        if j - i > best[1] - best[0]:
                            prot = str(Seq(s[i:j]).translate())
                            best = (i, j, prot)
                        i = j
                        break
                    j += 3
                else:
                    i = j
            i += 3
    return best


def cds_check(seq: str, ref_protein_len: int, tolerance: float = 0.05) -> dict:
    """Is there one complete, uninterrupted HA CDS of about the expected length?"""
    start, end, protein = longest_orf(seq)
    aa_len = len(protein)
    expected_ok = abs(aa_len - ref_protein_len) <= ref_protein_len * tolerance
    return {
        "cds_start": start,
        "cds_end": end,
        "cds_aa_length": aa_len,
        "cds_internal_stop": "*" in protein,
        "cds_complete": bool(protein) and expected_ok and "*" not in protein,
    }


def _aligner() -> Align.PairwiseAligner:
    al = Align.PairwiseAligner(mode="global")
    al.match_score = 2
    al.mismatch_score = -1
    al.open_gap_score = -10
    al.extend_gap_score = -0.5
    # End gaps are free: records are trimmed to different lengths, and charging for that
    # would read every short submission as divergent.
    al.end_gap_score = 0
    return al


def divergence(seq: str, reference: str, aligner: Align.PairwiseAligner | None = None) -> dict:
    """Nucleotide divergence from the reference over the aligned, unambiguous overlap.

    Positions where either sequence is ambiguous are excluded from both numerator and
    denominator, so a record with many Ns comes out neither artificially similar nor
    artificially divergent: its ambiguity is reported by its own metric instead.
    """
    al = aligner or _aligner()
    aln = al.align(reference.upper(), seq.upper())[0]
    a, b = str(aln[0]), str(aln[1])
    compared = mismatch = indel = 0
    for x, y in zip(a, b):
        if x == "-" or y == "-":
            indel += 1
            continue
        if x not in "ACGT" or y not in "ACGT":
            continue
        compared += 1
        if x != y:
            mismatch += 1
    return {
        "aligned_sites": compared,
        "mismatches": mismatch,
        "indel_sites": indel,
        "divergence": (mismatch / compared) if compared else 1.0,
    }


# ---------------------------------------------------------------------------
# Verdict
# ---------------------------------------------------------------------------

@dataclass
class QCResult:
    metrics: dict = field(default_factory=dict)
    failed: list[str] = field(default_factory=list)
    warned: list[str] = field(default_factory=list)

    @property
    def status(self) -> str:
        if self.failed:
            return "fail"
        if self.warned:
            return "warn"
        return "pass"


def evaluate(seq: str, reference: str, thresholds: dict, declared_subtype: str = "",
             aligner: Align.PairwiseAligner | None = None) -> QCResult:
    """Measure one record and apply the versioned thresholds to it."""
    rules = thresholds["rules"]
    s = str(seq).upper()

    amb_n, amb_frac = ambiguity(s)
    lead_n, trail_n = terminal_n_runs(s)
    ref_protein_len = len(str(Seq(reference[21:1728]).translate()).rstrip("*"))
    cds = cds_check(s, ref_protein_len)
    div = divergence(s, reference, aligner)

    m = {
        "length": len(s),
        "ambiguous_bases": amb_n,
        "ambiguous_fraction": round(amb_frac, 6),
        "leading_n_run": lead_n,
        "trailing_n_run": trail_n,
        **cds,
        **{k: (round(v, 6) if isinstance(v, float) else v) for k, v in div.items()},
    }

    res = QCResult(metrics=m)

    def hit(name: str) -> None:
        sev = rules[name]["severity"]
        (res.failed if sev == "fail" else res.warned).append(name)

    if m["length"] < rules["length_min"]["value"]:
        hit("length_min")
    if m["length"] > rules["length_max"]["value"]:
        hit("length_max")
    if amb_frac >= rules["ambiguous_fraction_fail"]["value"]:
        hit("ambiguous_fraction_fail")
    elif amb_frac >= rules["ambiguous_fraction_warn"]["value"]:
        hit("ambiguous_fraction_warn")
    if max(lead_n, trail_n) > rules["terminal_n_run_warn"]["value"]:
        hit("terminal_n_run_warn")
    if rules["cds_complete"]["value"] and not m["cds_complete"]:
        hit("cds_complete")
    if m["divergence"] >= rules["divergence_from_reference_fail"]["value"]:
        hit("divergence_from_reference_fail")
    elif m["divergence"] >= rules["divergence_from_reference_warn"]["value"]:
        hit("divergence_from_reference_warn")
    if declared_subtype and declared_subtype.upper() != rules["subtype_declared"]["value"].upper():
        hit("subtype_declared")

    return res
