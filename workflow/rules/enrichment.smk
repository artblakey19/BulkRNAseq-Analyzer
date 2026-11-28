GSEA_COLLECTION_IDS = [c["id"] for c in config["enrichment"]["gsea"]["collections"]]
ORA_DATABASE_IDS = [d["id"] for d in config["enrichment"]["ora"]["databases"]]
MSIGDB_GENE_SETS = RESULTS / "enrichment" / "msigdb_gene_sets.rds"


rule msigdb:
    output:
        MSIGDB_GENE_SETS,
    params:
        # KEGG is fetched by enrichKEGG in ora.R, not from MSigDB.
        collections = list(dict.fromkeys(
            GSEA_COLLECTION_IDS + [d for d in ORA_DATABASE_IDS if d != "KEGG"]
        )),
    log:
        "logs/enrichment/msigdb.log",
    conda:
        "../envs/r-enrichment.yaml"
    script:
        "../scripts/msigdb.R"


rule gsea:
    input:
        de = RESULTS / "de" / "{contrast}" / "deseq2_results.csv",
        gene_sets = MSIGDB_GENE_SETS,
    output:
        table = RESULTS / "enrichment" / "{contrast}" / "gsea_combined.csv",
        ranks = RESULTS / "enrichment" / "{contrast}" / "gsea_ranks.tsv",
    params:
        collections = GSEA_COLLECTION_IDS,
        ranking = config["enrichment"]["gsea"]["ranking"],
    log:
        "logs/enrichment/{contrast}_gsea.log",
    conda:
        "../envs/r-enrichment.yaml"
    script:
        "../scripts/gsea.R"


rule ora:
    input:
        de = RESULTS / "de" / "{contrast}" / "deseq2_results.csv",
        gene_sets = MSIGDB_GENE_SETS,
    output:
        table = RESULTS / "enrichment" / "{contrast}" / "ora_combined.csv",
        input_genes = RESULTS / "enrichment" / "{contrast}" / "ora_input_genes.csv",
    params:
        databases = ORA_DATABASE_IDS,
        primary = config["de"]["primary"],
        secondary = config["de"]["secondary"],
        min_input_genes = config["enrichment"]["ora"]["min_input_genes"],
        max_input_genes = config["enrichment"]["ora"]["max_input_genes"],
    log:
        "logs/enrichment/{contrast}_ora.log",
    conda:
        "../envs/r-enrichment.yaml"
    script:
        "../scripts/ora.R"


rule tfea:
    input:
        de = RESULTS / "de" / "{contrast}" / "deseq2_results.csv",
    output:
        scores = RESULTS / "tfea" / "{contrast}" / "tf_scores.tsv",
        targets = RESULTS / "tfea" / "{contrast}" / "tf_targets.tsv",
    log:
        "logs/tfea/{contrast}.log",
    conda:
        "../envs/py-decoupler.yaml"
    script:
        "../scripts/tfea.py"


rule progeny:
    input:
        de = RESULTS / "de" / "{contrast}" / "deseq2_results.csv",
    output:
        scores = RESULTS / "progeny" / "{contrast}" / "progeny_scores.tsv",
    log:
        "logs/progeny/{contrast}.log",
    conda:
        "../envs/py-decoupler.yaml"
    script:
        "../scripts/progeny.py"
