rule cmap:
    input:
        de = RESULTS / "de" / "{contrast}" / "deseq2_results.csv",
    output:
        hits = RESULTS / "cmap" / "{contrast}" / "l2s2_hits.tsv",
        input_genes = RESULTS / "cmap" / "{contrast}" / "l2s2_input_genes.tsv",
    params:
        top_up = config["cmap"]["top_up"],
        top_down = config["cmap"]["top_down"],
    log:
        "logs/cmap/{contrast}.log",
    conda:
        "../envs/py-requests.yaml"
    script:
        "../scripts/l2s2_query.py"


VERSIONED_PACKAGES = {
    "r-deseq2": ["DESeq2", "apeglm"],
    "r-enrichment": ["fgsea", "clusterProfiler", "msigdbr", "org.Hs.eg.db"],
    "py-decoupler": ["decoupler"],
}


# Recorded from inside each analysis env: the report renders in the quarto env,
# so its own sessionInfo() never sees these packages.
rule versions_r:
    output:
        RESULTS / "versions" / "{env}.tsv",
    wildcard_constraints:
        env = "r-[a-z0-9-]+",
    params:
        packages = lambda wildcards: VERSIONED_PACKAGES[wildcards.env],
    log:
        "logs/versions/{env}.log",
    conda:
        "../envs/{env}.yaml"
    script:
        "../scripts/versions.R"


rule versions_py:
    output:
        RESULTS / "versions" / "{env}.tsv",
    wildcard_constraints:
        env = "py-[a-z0-9-]+",
    params:
        packages = lambda wildcards: VERSIONED_PACKAGES[wildcards.env],
    log:
        "logs/versions/{env}.log",
    conda:
        "../envs/{env}.yaml"
    script:
        "../scripts/versions.py"


rule render_report:
    input:
        qc_summary = RESULTS / "qc" / "qc_summary.tsv",
        pca = RESULTS / "exploratory" / "pca.rds",
        dds_vst = RESULTS / "exploratory" / "dds_vst.rds",
        de = DE_OUTPUTS,
        gsea = GSEA_OUTPUTS,
        ora = ORA_OUTPUTS,
        tf = TFEA_OUTPUTS,
        progeny = PROGENY_OUTPUTS,
        l2s2 = CMAP_OUTPUTS,
        versions = VERSION_OUTPUTS,
        # Resolved against the workflow source (repo root native, /app in
        # Docker) rather than the Snakemake workdir (/project bind-mount in
        # Docker), so the baked template is found regardless of CWD.
        template = str(Path(workflow.basedir).parent / "report" / "template.qmd"),
    output:
        html = RESULTS / "report" / "report.html",
    log:
        "logs/report/render.log",
    conda:
        "../envs/quarto.yaml"
    script:
        "../scripts/render_report.R"
