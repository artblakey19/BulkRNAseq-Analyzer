# Bulk RNA-seq Analyzer Workflow

[![Smoke test](https://github.com/artblakey19/BulkRNAseq-Analyzer/actions/workflows/test.yml/badge.svg)](https://github.com/artblakey19/BulkRNAseq-Analyzer/actions/workflows/test.yml)
[![Docker](https://github.com/artblakey19/BulkRNAseq-Analyzer/actions/workflows/docker.yml/badge.svg)](https://github.com/artblakey19/BulkRNAseq-Analyzer/actions/workflows/docker.yml)
[![License: MIT](https://img.shields.io/badge/License-MIT-yellow.svg)](LICENSE)

[![Open in Colab](https://colab.research.google.com/assets/colab-badge.svg)](https://colab.research.google.com/github/artblakey19/BulkRNAseq-Analyzer/blob/main/notebooks/colab_pipeline.ko.ipynb)
[![run with conda](https://img.shields.io/badge/run%20with-conda-44A833?logo=anaconda&logoColor=white)](https://docs.conda.io)
[![run with docker](https://img.shields.io/badge/run%20with-docker-2496ED?logo=docker&logoColor=white)](https://www.docker.com)
[![run with jupyter](https://img.shields.io/badge/run%20with-jupyter-F37626?logo=jupyter&logoColor=white)](https://jupyter.org)

[EN](README.md) · **한국어**

**nf-core/rnaseq**의 salmon gene-count 출력을 입력으로 받아, **MultiQC**, **DESeq2**, **GSEA(MsigDB)**, **ORA(ClusterProfiler)**, **TFEA(CollecTRI)**, **PROGENy pathway scoring**, **L2S2 (LINCS L1000) cMap** 결과를 HTML 리포트로 생성하는 Snakemake 파이프라인

## Workflow

![rulegraph](docs/rulegraph.svg)

## Quick start

nf-core/rnaseq 분석 결과물 두 개가 필요:

- `salmon.merged.gene_counts_length_scaled.tsv` — count 행렬
- `multiqc_report_data/` — 같은 nf-core 런의 MultiQC 데이터 디렉터리

선택적으로 `pipeline_info/` 디렉터리를 입력하면 nf-core/rnaseq의 audit trail이 추가됨.

### Colab에서 실행
[![Open in Colab](https://colab.research.google.com/assets/colab-badge.svg)](https://colab.research.google.com/github/artblakey19/BulkRNAseq-Analyzer/blob/main/notebooks/colab_pipeline.ko.ipynb)

### 로컬 실행(네이티브)
입력 데이터를 프로젝트 디렉토리 아래에 두고 `init` 단계에서 정확한 경로를 입력한다.

```bash
# 1. Snakemake 설치 (Python venv)
python3 -m venv .venv
.venv/bin/pip install snakemake pandas

# 2. config 생성
#    위 입력 파일을 자동 탐지. condition 이름을 정하고 샘플을 번호(예: 1-3)로 지정,
#    contrast를 고른 뒤 전체를 확인받고 생성.
#    config/config.yaml, config/samples.tsv, config/contrasts.tsv 생성.
.venv/bin/python workflow/scripts/init_project.py

# 3. dry-run 확인 (선택 — 본 실행 전 DAG 검증)
.venv/bin/snakemake \
  --snakefile workflow/Snakefile \
  --configfile config/config.yaml \
  --use-conda -n

# 4. 실행
.venv/bin/snakemake \
  --snakefile workflow/Snakefile \
  --configfile config/config.yaml \
  --use-conda --cores all
```

HTML Report는 `results/report/report.html`에 생성됨.

### 로컬 실행(Docker)

Docker volume을 바인드할 디렉터리에 counts TSV와 `multiqc_report_data/`를 둔다.

3가지 서브 커맨드

- `init`: config 생성
- `all`: 분석 파이프라인 실행(기본 커맨드)
- `jupyter`: JupyterLab 실행

```bash
# 1. config 생성 (샘플 정보 입력)
# Time Zone은 실행 시간 기록에 필요
# example: -e TZ=Asia/Seoul, -e TZ=America/New_York

docker run --rm -it \
    -v "$PWD":/project \
    -e TZ=<zone> \
    ghcr.io/artblakey19/bulk-rnaseq:latest init

# 2. 생성된 config로 파이프라인 실행
docker run --rm \
    -v "$PWD":/project \
    -e TZ=<zone> \
    ghcr.io/artblakey19/bulk-rnaseq:latest \
    --configfile config/config.yaml --cores all

# 3. (선택) JupyterLab으로 결과 interactive 탐색
docker run --rm \
    -v "$PWD":/project \
    -e TZ=<zone> \
    -p 8888:8888 \
    ghcr.io/artblakey19/bulk-rnaseq:latest jupyter
```

### 로컬 실행(Docker Compose)

프로젝트 루트에 `compose.yaml`로 저장:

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

### 이미지 업데이트

```bash
docker pull ghcr.io/artblakey19/bulk-rnaseq:latest   # docker run 사용 시
docker compose pull                                  # docker compose 사용 시
docker image prune                                   # 캐시 정리(선택)
```

## 리포트 섹션

| 단계                                 | 방법                                                       | 주 산출물                                                              |
| ------------------------------------ | ---------------------------------------------------------- | ---------------------------------------------------------------------- |
| **QC**                         | MultiQC 집계. plot 지표는 정량 도구에 따라 다름(Salmon vs STAR + RSeQC). | 샘플별 QC 표, library-size·핵심 지표 plot.                            |
| **탐색 분석**                  | VST 변환 후 top-500 variable gene PCA, Euclidean 샘플 거리. | PCA, scree, dendrogram, 샘플 거리 heatmap.                            |
| **차등발현**                   | DESeq2 Wald test + apeglm LFC shrinkage.                   | DEG 요약, volcano, MA, top-30 DEG heatmap, 전체 결과.                 |
| **Gene-set enrichment (GSEA)** | pre-ranked GSEA (ranking matric: Wald stat).               | MSigDB H / C2:CP (Reactome, WikiPathways, PID, BioCarta) / C2:CGP / C6 |
| **Over-representation (ORA)**  | `clusterProfiler::enricher()` + KEGG live REST.          | DB(GOBP, KEGG, Reactome, Hallmark)별 top-10 up/down                    |
| **TFEA**                  | decoupler + ULM + CollecTRI                               | Top-30 TF + 전체 score + score별 target 기여도                         |
| **Pathway 활성도**             | decoupler MLM + PROGENy                                    | Contrast 단위 pathway activity bar chart (input: DESeq2 Wald stat).   |
| **cMap**         | Up/down DEG signature로 L2S2 paired query.                 | Ranked perturbagen                                                     |
| **Audit trail**                | Config snapshot, MD5, 분석 도구 버전, session info, nf-core `pipeline_info/`. | 재현성 정보                                                            |

## 저장소 구조

```
BulkRNAseq-Analyzer/
├── config/
│   ├── config.yaml              # 전역 설정
│   ├── samples.tsv              # 샘플 메타데이터
│   └── contrasts.tsv            # DE 비교 정의
├── workflow/
│   ├── Snakefile
│   ├── rules/                   # qc.smk, de.smk, enrichment.smk, report.smk
│   ├── envs/                    # 단계별 conda env yaml
│   └── scripts/                 # R / Python 구현
├── report/
│   ├── template.qmd             # Quarto 리포트 진입점
│   └── sections/                # 분석 단계별 partial
├── notebooks/
│   ├── explore.ipynb            # 로컬 JupyterLab
│   └── colab_pipeline.ipynb     # Google Colab
├── docker/                      # entrypoint + 서브커맨드 디스패치
├── Dockerfile
├── docs/rulegraph.svg
└── results/                     # 파이프라인 출력 (gitignored)
```

---

## Reference

### 정량화·카운트·QC

- **Salmon** — Patro R. et al. *Salmon provides fast and bias-aware quantification of transcript expression.* Nat Methods 14, 417–419 (2017). https://doi.org/10.1038/nmeth.4197
- **tximport** — Soneson C., Love M.I., Robinson M.D. *Differential analyses for RNA-seq: transcript-level estimates improve gene-level inferences.* F1000Research 4:1521 (2015). https://doi.org/10.12688/f1000research.7563.2
- **MultiQC** — Ewels P. et al. *MultiQC: summarize analysis results for multiple tools and samples in a single report.* Bioinformatics 32(19), 3047–3048 (2016). https://doi.org/10.1093/bioinformatics/btw354

### 차등발현

- **DESeq2** — Love M.I., Huber W., Anders S. *Moderated estimation of fold change and dispersion for RNA-seq data with DESeq2.* Genome Biol. 15, 550 (2014). https://doi.org/10.1186/s13059-014-0550-8
- **apeglm** — Zhu A., Ibrahim J.G., Love M.I. *Heavy-tailed prior distributions for sequence count data: removing the noise and preserving large differences.* Bioinformatics 35(12), 2084–2092 (2019). https://doi.org/10.1093/bioinformatics/bty895

### Gene-set 분석

- **GSEA(Method)** — Subramanian A. et al. *Gene set enrichment analysis: a knowledge-based approach for interpreting genome-wide expression profiles.* PNAS 102(43), 15545–15550 (2005). https://doi.org/10.1073/pnas.0506580102
- **fgsea** — Korotkevich G. et al. *Fast gene set enrichment analysis.* bioRxiv (2021). https://doi.org/10.1101/060012
- **clusterProfiler 4.0** — Wu T. et al. *clusterProfiler 4.0: a universal enrichment tool for interpreting omics data.* The Innovation 2(3), 100141 (2021). https://doi.org/10.1016/j.xinn.2021.100141
- **MSigDB / Hallmark** — Liberzon A. et al. *The Molecular Signatures Database (MSigDB) Hallmark Gene Set Collection.* Cell Systems 1(6), 417–425 (2015). https://doi.org/10.1016/j.cels.2015.12.004

### 조절·pathway 활성도 추정

- **decoupleR / decoupler-py** — Badia-i-Mompel P. et al. *decoupleR: ensemble of computational methods to infer biological activities from omics data.* Bioinformatics Advances 2(1), vbac016 (2022). https://doi.org/10.1093/bioadv/vbac016
- **CollecTRI** — Müller-Dott S. et al. *Expanding the coverage of regulons from high-confidence prior knowledge for accurate estimation of transcription factor activities.* Nucleic Acids Research gkad841 (2023). https://doi.org/10.1093/nar/gkad841
- **PROGENy** — Schubert M. et al. *Perturbation-response genes reveal signaling footprints in cancer gene expression.* Nat Commun 9, 20 (2018). https://doi.org/10.1038/s41467-017-02391-6

### cMap / connectivity

- **L1000 Connectivity Map** — Subramanian A. et al. *A next generation Connectivity Map: L1000 platform and the first 1,000,000 profiles.* Cell 171(6), 1437–1452 (2017). https://doi.org/10.1016/j.cell.2017.10.049
- **L2S2** — L1000 signature 검색 (Ma'ayan Lab). https://l2s2.maayanlab.cloud
