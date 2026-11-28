# Bulk RNA-seq Analysis Analyzer Workflow

[![Smoke test](https://github.com/artblakey19/BulkRNAseq-Analyzer/actions/workflows/test.yml/badge.svg)](https://github.com/artblakey19/BulkRNAseq-Analyzer/actions/workflows/test.yml)
[![Docker](https://github.com/artblakey19/BulkRNAseq-Analyzer/actions/workflows/docker.yml/badge.svg)](https://github.com/artblakey19/BulkRNAseq-Analyzer/actions/workflows/docker.yml)
[![License: MIT](https://img.shields.io/badge/License-MIT-yellow.svg)](LICENSE)

[![Open in Colab](https://colab.research.google.com/assets/colab-badge.svg)](https://colab.research.google.com/github/artblakey19/BulkRNAseq-Analyzer/blob/main/notebooks/colab_pipeline.ipynb)
[![run with conda](https://img.shields.io/badge/run%20with-conda-44A833?logo=anaconda&logoColor=white)](https://docs.conda.io)
[![run with docker](https://img.shields.io/badge/run%20with-docker-2496ED?logo=docker&logoColor=white)](https://www.docker.com)
[![run with jupyter](https://img.shields.io/badge/run%20with-jupyter-F37626?logo=jupyter&logoColor=white)](https://jupyter.org)

**EN** · [한국어](README.ko.md)

Snakemake pipeline that takes salmon gene-count output from **nf-core/rnaseq** and produces HTML reports combining **MultiQC**, **DESeq2**, **GSEA (MSigDB)**, **ORA (clusterProfiler)**, **TFEA (CollecTRI)**, **PROGENy pathway scoring**, and **L2S2 (LINCS L1000) cMap** results.

## Workflow

![rulegraph](docs/rulegraph.svg)

## Quick start

You need two outputs from a prior nf-core/rnaseq run:

- `salmon.merged.gene_counts_length_scaled.tsv` — counts matrix
- `multiqc_report_data/` — MultiQC data directory from the same nf-core run

Optionally put `pipeline_info/` directory to add audit trail of nf-core/rnaseq in the report.

### Run in Colab
[![Open in Colab](https://colab.research.google.com/assets/colab-badge.svg)](https://colab.research.google.com/github/artblakey19/BulkRNAseq-Analyzer/blob/main/notebooks/colab_pipeline.ipynb)

### Run locally (native)
Place the input data under the project directory and supply the exact paths at the `init` step.

```bash
# 1. Install Snakemake (Python venv)
python3 -m venv .venv
.venv/bin/pip install snakemake pandas

# 2. Generate config
#    Detects the inputs above; you name each condition and pick its samples
#    by number (e.g. 1-3), choose contrasts, and review before anything is written.
#    Writes config/config.yaml, config/samples.tsv, config/contrasts.tsv.
.venv/bin/python workflow/scripts/init_project.py

# 3. Dry-run (optional — verifies DAG before running)
.venv/bin/snakemake \
  --snakefile workflow/Snakefile \
  --configfile config/config.yaml \
  --use-conda -n

# 4. Run
.venv/bin/snakemake \
  --snakefile workflow/Snakefile \
  --configfile config/config.yaml \
  --use-conda --cores all
```

HTML report is written to `results/report/report.html`.

### Run locally (Docker)

Place the counts TSV and `multiqc_report_data/` in the directory that will be bind-mounted as the Docker volume.

Three sub-commands:

- `init` — generate config
- `all` — run the pipeline (default)
- `jupyter` — launch JupyterLab

```bash
# 1. Generate config (enter sample information at the prompts)
# TZ is needed so run timestamps are recorded in your local time.
# example: -e TZ=Asia/Seoul, -e TZ=America/New_York

docker run --rm -it \
    -v "$PWD":/project \
    -e TZ=<zone> \
    ghcr.io/artblakey19/bulk-rnaseq:latest init

# 2. Run the pipeline against the generated config
docker run --rm \
    -v "$PWD":/project \
    -e TZ=<zone> \
    ghcr.io/artblakey19/bulk-rnaseq:latest \
    --configfile config/config.yaml --cores all

# 3. (Optional) Launch JupyterLab to explore results interactively
docker run --rm \
    -v "$PWD":/project \
    -e TZ=<zone> \
    -p 8888:8888 \
    ghcr.io/artblakey19/bulk-rnaseq:latest jupyter
```

### Run locally (Docker Compose)

Save as `compose.yaml` at the project root:

```yaml
x-base: &base
  image: ghcr.io/artblakey19/bulk-rnaseq:latest
  volumes:
    - ./:/project
  environment:
    - TZ=Asia/Seoul

services:
  init:
    <<: *base
    stdin_open: true
    tty: true
    command: init

  run:
    <<: *base
    command: ["--configfile", "config/config.yaml", "--cores", "all"]

  jupyter:
    <<: *base
    ports:
      - "8888:8888"
    command: jupyter
```

```bash
docker compose run --rm init
docker compose run --rm run
docker compose up jupyter
```

### Updating the image

```bash
docker pull ghcr.io/artblakey19/bulk-rnaseq:latest   # docker run users
docker compose pull                                  # docker compose users
docker image prune                                   # optional cleanup
```

## Report sections

| Stage                          | Method                                                          | Primary deliverable                                                    |
| ------------------------------ | --------------------------------------------------------------- | ---------------------------------------------------------------------- |
| **QC**                         | MultiQC aggregation; plotted metrics depend on the quantifier (Salmon vs STAR + RSeQC). | Per-sample QC table, library-size and key-metric plots.               |
| **Exploratory**                | VST; PCA on top-500 variable genes; Euclidean sample distances. | PCA, scree, dendrogram, sample-distance heatmap.                       |
| **Differential expression**    | DESeq2 Wald test + apeglm LFC shrinkage.                        | DEG summary, volcano, MA, top-30 DEG heatmap, full results table.      |
| **Gene-set enrichment (GSEA)** | Pre-ranked GSEA (ranking metric: Wald stat).                    | MSigDB H / C2:CP (Reactome, WikiPathways, PID, BioCarta) / C2:CGP / C6 |
| **Over-representation (ORA)**  | `clusterProfiler::enricher()` + KEGG live REST.                 | Per-DB (GO BP, KEGG, Reactome, Hallmark) top-10 up / down              |
| **TFEA**                | decoupler + ULM + CollecTRI                                     | Top-30 TFs + full score table + per-target contributions to each score |
| **Pathway activity**           | decoupler MLM + PROGENy                                         | Per-contrast pathway activity bar chart (input: DESeq2 Wald stat).     |
| **cMap**         | L2S2 paired query on up / down DEG signatures.                  | Ranked perturbagens                                                    |
| **Audit trail**                | Config snapshot, MD5, analysis tool versions, session info, nf-core `pipeline_info/`. | Reproducibility block                                                  |

## Repository layout

```
BulkRNAseq-Analyzer/
├── config/
│   ├── config.yaml              # global settings
│   ├── samples.tsv              # sample metadata
│   └── contrasts.tsv            # DE comparison definitions
├── workflow/
│   ├── Snakefile
│   ├── rules/                   # qc.smk, de.smk, enrichment.smk, report.smk
│   ├── envs/                    # per-rule conda env yamls
│   └── scripts/                 # R / Python implementations
├── report/
│   ├── template.qmd             # Quarto report entry
│   └── sections/                # per-stage partials
├── notebooks/
│   ├── explore.ipynb            # local JupyterLab
│   └── colab_pipeline.ipynb     # Google Colab
├── docker/                      # entrypoint + sub-command dispatch
├── Dockerfile
├── docs/rulegraph.svg
└── results/                     # pipeline output (gitignored)
```

---

## Reference

### Quantification, counts, QC

- **Salmon** — Patro R. et al. *Salmon provides fast and bias-aware quantification of transcript expression.* Nat Methods 14, 417–419 (2017). https://doi.org/10.1038/nmeth.4197
- **tximport** — Soneson C., Love M.I., Robinson M.D. *Differential analyses for RNA-seq: transcript-level estimates improve gene-level inferences.* F1000Research 4:1521 (2015). https://doi.org/10.12688/f1000research.7563.2
- **MultiQC** — Ewels P. et al. *MultiQC: summarize analysis results for multiple tools and samples in a single report.* Bioinformatics 32(19), 3047–3048 (2016). https://doi.org/10.1093/bioinformatics/btw354

### Differential expression

- **DESeq2** — Love M.I., Huber W., Anders S. *Moderated estimation of fold change and dispersion for RNA-seq data with DESeq2.* Genome Biol. 15, 550 (2014). https://doi.org/10.1186/s13059-014-0550-8
- **apeglm** — Zhu A., Ibrahim J.G., Love M.I. *Heavy-tailed prior distributions for sequence count data: removing the noise and preserving large differences.* Bioinformatics 35(12), 2084–2092 (2019). https://doi.org/10.1093/bioinformatics/bty895

### Gene-set analysis

- **GSEA (method)** — Subramanian A. et al. *Gene set enrichment analysis: a knowledge-based approach for interpreting genome-wide expression profiles.* PNAS 102(43), 15545–15550 (2005). https://doi.org/10.1073/pnas.0506580102
- **fgsea** — Korotkevich G. et al. *Fast gene set enrichment analysis.* bioRxiv (2021). https://doi.org/10.1101/060012
- **clusterProfiler 4.0** — Wu T. et al. *clusterProfiler 4.0: a universal enrichment tool for interpreting omics data.* The Innovation 2(3), 100141 (2021). https://doi.org/10.1016/j.xinn.2021.100141
- **MSigDB / Hallmark** — Liberzon A. et al. *The Molecular Signatures Database (MSigDB) Hallmark Gene Set Collection.* Cell Systems 1(6), 417–425 (2015). https://doi.org/10.1016/j.cels.2015.12.004

### Regulatory and pathway activity inference

- **decoupleR / decoupler-py** — Badia-i-Mompel P. et al. *decoupleR: ensemble of computational methods to infer biological activities from omics data.* Bioinformatics Advances 2(1), vbac016 (2022). https://doi.org/10.1093/bioadv/vbac016
- **CollecTRI** — Müller-Dott S. et al. *Expanding the coverage of regulons from high-confidence prior knowledge for accurate estimation of transcription factor activities.* Nucleic Acids Research gkad841 (2023). https://doi.org/10.1093/nar/gkad841
- **PROGENy** — Schubert M. et al. *Perturbation-response genes reveal signaling footprints in cancer gene expression.* Nat Commun 9, 20 (2018). https://doi.org/10.1038/s41467-017-02391-6

### cMap / connectivity

- **L1000 Connectivity Map** — Subramanian A. et al. *A next generation Connectivity Map: L1000 platform and the first 1,000,000 profiles.* Cell 171(6), 1437–1452 (2017). https://doi.org/10.1016/j.cell.2017.10.049
- **L2S2** — L1000 signature search (Ma'ayan Lab). https://l2s2.maayanlab.cloud
