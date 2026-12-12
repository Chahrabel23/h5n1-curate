# h5n1-curate

A reproducible curation and QC workflow for public influenza A H5N1 haemagglutinin
records, built around the problem that makes avian influenza data hard to use: the same
host, place and date are written several different ways by different submitters, and some
records are not what they say they are.

The set it runs on spans human, animal and environmental samples, because that is where
H5N1 surveillance currently sits and because a dataset assembled across those sectors
breaks in ways a single-sector dataset does not.

## What it does

Four stages, driven by Snakemake:

1. **Fetch** 222 pinned accessions from NCBI Nucleotide and checksum what came back.
2. **Harmonise** host, place and date against controlled vocabularies.
3. **QC** every sequence against versioned thresholds.
4. **Report** what passed, what did not, and which sector each loss came from.

```bash
pip install -e ".[test,workflow]"   # or ".[test]" alone to run the tests without Snakemake
snakemake -c1          # fetch, curate, report
pytest                 # 56 tests, including a frozen regression over the whole set
```

The library and its tests run on Python 3.10 and later. Snakemake itself needs 3.11 or
later, which is why it sits in its own `workflow` extra rather than in the test
dependencies.

Outputs land in `results/`: `curated.tsv` (every record, verbatim and normalised fields
side by side), `passed.tsv` (the usable subset), `flags.tsv` (one row per record per
flag), `report.html`, and `run.json` with tool versions and input checksums.

## What it found

On the 222-record benchmark set, under thresholds v1.1.0:

| | records |
|---|---|
| pass | 197 |
| warn | 6 |
| fail | 19 |

The interesting part is the 19 failures and 6 warnings.

**Seventeen records are not H5 at all.** An NCBI text query for H5N1 returns H9N2, H1N1,
H1N2 and H3N2 records alongside the real ones. Sixteen of the seventeen declare a
non-H5N1 subtype of their own, so an annotation filter would have removed them. The
seventeenth is the interesting one.

**That seventeenth record is annotated H5N1 but carries an H3 HA.** `PZ039261.1` is deposited as
A/Hong Kong/02/2022(H5N1), segment 4, from a human host. Its sequence sits 13.4%
divergent from an H3N2 record in the same set and 47.2% from the H5 reference, and its
annotated 566 aa protein is 86% identical to that H3N2 HA against 41 to 43% for every H5
record tested. A subtype-annotation filter keeps this record. A divergence check does not.
This is the kind of thing worth raising with the submitting centre rather than silently
dropping, which is why the pipeline flags rather than deletes.

**One H5N2 record passes divergence and warns only on subtype.** `FJ750571.1` is
genuinely an H5 HA on an N2 background, so the two rules disagree, correctly. They are
reported separately for that reason.

**Seven environmental records were being lost to "unknown".** Records with a blank `/host`
but an `/isolation_source` of `LBM-Waste water`, `drinking water` or `water` are
environmental samples. An early version resolved the blank host first and never consulted
the isolation source, which filed all seven as unknown host. A unit test caught it. Fixing
it took the environmental sector from 3 records to 10, so the bug had been hiding 70% of
the sector the dataset exists to compare against.

## Why the design is the way it is

**Thresholds are versioned data, not numbers in code.** `config/qc_thresholds.yaml`
carries a version, a severity and a written rationale for every rule, plus a changelog.
`tests/fixtures/expected_qc.tsv` freezes the verdict for all 222 records, and a test
asserts that the fixture's threshold version matches the config. Change a threshold
without regenerating the fixture and the suite fails. The diff on that fixture is then the
record of what the change actually did.

**Vocabularies are TSV files.** `resources/vocab/` holds 67 host terms mapped to 55 taxa,
each with an NCBI Taxonomy ID, plus 20 country spellings and 97 subdivision spellings covering 55
distinct administrative divisions. A curator adds
a province without touching Python, and the change arrives as a reviewable diff. In this
set that work is not optional: 67 distinct host strings describe about 20 actual taxa,
`Bos taurus` and `cattle` and `dairy cow` are one animal, `Mallard Duck` and
`Anas platyrhynchos` are one bird, and `USA: MN` and `USA: Illinois` are the same field
written two different ways.

**Nothing verbatim is overwritten.** Every normalised column sits next to the value the
submitter wrote. Where a mapping fails, the record gets a flag such as
`geo_subdivision_unmapped` instead of a guess.

**Dates are truncated, never padded.** `Nov-2024` becomes `2024-11` with precision
`month`, not `2024-11-01`. Padding a partial date invents a day that nobody observed, and
it is invisible downstream. The benchmark set has four date formats, 21 records at
coarser than day precision and one whose date will not parse at all.

**Failing is rare and loud; warning is normal.** Only length, heavy ambiguity and extreme
divergence fail a record. An incomplete CDS, a declared subtype that disagrees with the
sequence, and thin metadata all warn, because for an under-sampled host or country a
degraded record is often the only record there is. The report breaks pass rate down by
sector so an uneven loss is visible rather than averaged away.

**The benchmark set is deliberately difficult.** It is not a random sample. It is balanced
across sectors and loaded with the records that break naive curation.
`resources/benchmark_rationale.tsv` says why each accession is in it.

## The set

222 records, 64 distinct host strings, 18 countries.

| sector | records |
|---|---|
| animal | 171 |
| human | 37 |
| environmental | 10 |
| unknown | 4 |

Within animal: 67 wild bird, 43 livestock, 35 poultry, 15 companion animal, 7 farmed
mink, 3 marine mammal, 1 tick. Hosts include dairy cattle, domestic cats, swine, a
South American sea lion, a southern elephant seal and a seabird soft tick, which is
roughly the current host range of the panzootic.

## Layout

```
config/
  config.yaml              paths and run settings
  qc_thresholds.yaml       versioned thresholds, severities, rationale, changelog
resources/
  accessions.txt           the pinned benchmark set
  benchmark_rationale.tsv  why each accession is in it
  reference/               NC_007362.1, A/goose/Guangdong/1/1996 HA
  vocab/                   host.tsv, country.tsv, subdivision.tsv
src/h5n1curate/
  vocab.py                 vocabulary loading and key normalisation
  metadata.py              host, place and date harmonisation
  qc.py                    sequence metrics and threshold application
workflow/scripts/
  fetch_records.py         pinned download, checksummed
  curate.py                harmonise, QC, write tables
  make_report.py           HTML report and summary.json
tests/
  test_metadata.py         harmonisation, on the real strings from the set
  test_qc.py               metrics, verdicts, frozen regression
  make_fixtures.py         regenerate the frozen expectations deliberately
docs/
  field_mapping.tsv        output column to PHA4GE field, with the gaps named
```

## Field names

Output columns follow [PHA4GE](https://pha4ge.org/) contextual-data field names where an
equivalent exists, in snake_case. `docs/field_mapping.tsv` maps every column to its PHA4GE
field and names the ones that have no equivalent, including
`sample_collection_date_precision` and the ISO 3166 codes. The gaps are written down
rather than papered over, because a claim of compliance that has not been checked is worse
than a mapping table.

## Limits

- One segment. HA only. The same approach extends to the other seven, but reassortment
  checks across segments are not implemented.
- Divergence is measured against a single 1996 reference, which is enough to separate H5
  from other subtypes and nowhere near enough for clade assignment. Clade calling belongs
  to a tool built for it.
- The ORF finder searches the forward strand only. A record needing reverse-complementing
  is reported as an incomplete CDS rather than silently corrected, which is the intended
  behaviour but means the flag has two possible causes.
- The subdivision vocabulary covers only the countries present in this benchmark set.
- `cds_complete` fires on 10 records. Some are genuine truncations and some are records
  whose annotated CDS does not match the longest forward ORF. The flag does not yet tell
  those apart.

## Data

All sequence data is from NCBI Nucleotide, retrieved by the accessions in
`resources/accessions.txt`. Reference: `NC_007362.1`, influenza A virus
A/goose/Guangdong/1/1996(H5N1) segment 4, 1760 nt, CDS 22..1728. Host taxonomy resolved
against NCBI Taxonomy. No restricted or pre-publication data is used and none is required.

## Licence

MIT. See `LICENSE`.
