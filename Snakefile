# Curation and QC of public H5N1 HA records.
#
#   snakemake -c1                 full run: fetch, curate, report
#   snakemake -c1 --forcerun all  re-fetch even if the GenBank file is present
#   pytest                        regression tests against frozen expectations
#
# The fetch step is the only one that touches the network. Once data/h5n1_ha.gb exists,
# curation and reporting are offline and deterministic.

configfile: "config/config.yaml"

OUT = config["outdir"]

rule all:
    input:
        f"{OUT}/report.html",
        f"{OUT}/summary.json",
        f"{OUT}/passed.tsv",

rule fetch:
    input:
        accessions=config["accessions"],
    output:
        genbank="data/h5n1_ha.gb",
        manifest="data/fetch_manifest.json",
    params:
        key=config.get("ncbi_api_key", ""),
    shell:
        "python workflow/scripts/fetch_records.py "
        "--accessions {input.accessions} "
        "--out-genbank {output.genbank} "
        "--out-manifest {output.manifest} "
        "{params.key:q}"

rule curate:
    input:
        genbank="data/h5n1_ha.gb",
        reference=config["reference"],
        thresholds=config["thresholds"],
    output:
        curated=f"{OUT}/curated.tsv",
        passed=f"{OUT}/passed.tsv",
        flags=f"{OUT}/flags.tsv",
        run=f"{OUT}/run.json",
    params:
        vocab=config["vocab_dir"],
        outdir=OUT,
    shell:
        "python workflow/scripts/curate.py "
        "--genbank {input.genbank} --reference {input.reference} "
        "--thresholds {input.thresholds} --vocab-dir {params.vocab} "
        "--outdir {params.outdir}"

rule report:
    input:
        curated=f"{OUT}/curated.tsv",
        flags=f"{OUT}/flags.tsv",
        run=f"{OUT}/run.json",
        thresholds=config["thresholds"],
    output:
        html=f"{OUT}/report.html",
        summary=f"{OUT}/summary.json",
    shell:
        "python workflow/scripts/make_report.py "
        "--curated {input.curated} --flags {input.flags} --run {input.run} "
        "--thresholds {input.thresholds} "
        "--out-html {output.html} --out-summary {output.summary}"
