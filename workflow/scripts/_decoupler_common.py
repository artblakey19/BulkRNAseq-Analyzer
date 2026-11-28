"""Shared helpers for decoupler-py per-contrast scripts (tfea.py, progeny.py).

Both scripts:
- write logs through the same per-contrast log sink
- collapse a DESeq2 results CSV into a 1xN "condition" matrix on `stat`
- BH-adjust p-values

Centralizing here so the two scripts cannot drift in subtle ways
(filtering rules, NaN handling, log formatting).
"""
from __future__ import annotations

import logging
import sys
from pathlib import Path

import numpy as np
import pandas as pd


def setup_logger(log_path: Path, name: str) -> logging.Logger:
    log_path = Path(log_path)
    log_path.parent.mkdir(parents=True, exist_ok=True)
    logging.basicConfig(
        filename=str(log_path),
        level=logging.INFO,
        format="%(asctime)s %(levelname)s %(message)s",
    )
    sys.stderr = open(log_path, "a")
    return logging.getLogger(name)


def bh_adjust(pvals) -> np.ndarray:
    """Benjamini-Hochberg FDR. Preserves NaN positions; monotonic from largest."""
    p = np.asarray(pvals, dtype=float)
    out = np.full_like(p, np.nan)
    valid = ~np.isnan(p)
    n = int(valid.sum())
    if n == 0:
        return out
    pv = p[valid]
    order = np.argsort(pv)
    ranks = np.empty(n, dtype=int)
    ranks[order] = np.arange(1, n + 1)
    adj = np.minimum(1.0, pv * n / ranks)
    sorted_adj = adj[order]
    sorted_adj = np.minimum.accumulate(sorted_adj[::-1])[::-1]
    adj_out = np.empty(n)
    adj_out[order] = sorted_adj
    out[valid] = adj_out
    return out


def load_de_stat_matrix(
    de_csv_path: Path, logger: logging.Logger
) -> pd.DataFrame:
    """Read DESeq2 results CSV into a 1xN samples-by-genes matrix on `stat`.

    Drops rows with empty/NaN gene_name or non-finite stat, collapses duplicate
    gene_name by mean, returns a one-row DataFrame indexed `["condition"]`
    suitable as `data` for `decoupler.mt.*`.
    """
    de_res = pd.read_csv(de_csv_path)
    required = ["gene_name", "stat"]
    missing = [c for c in required if c not in de_res.columns]
    if missing:
        raise ValueError(f"DE results missing required columns: {missing}")

    raw_gene = de_res["gene_name"]
    gene_str = raw_gene.astype(str).str.strip()
    stat = pd.to_numeric(de_res["stat"], errors="coerce")
    mask = raw_gene.notna() & gene_str.ne("") & np.isfinite(stat)

    stat_tbl = (
        pd.DataFrame({"gene_name": gene_str[mask], "stat": stat[mask]})
        .groupby("gene_name", as_index=False)["stat"]
        .mean()
    )

    mat = (
        stat_tbl.set_index("gene_name")["stat"]
        .astype(float)
        .to_frame()
        .T
    )
    mat.index = ["condition"]
    mat.index.name = "sample"
    logger.info("Built decoupler input: %d genes x 1 condition", mat.shape[1])
    return mat


def ulm_contribution_table(
    mat: pd.DataFrame, net: pd.DataFrame, score_by_source: pd.Series
) -> pd.DataFrame:
    """Split each source's ULM score into per-target contributions.

    ULM scores a source as the t-value of the Pearson correlation between its
    weight vector (0 for non-targets) and the gene statistic. Centred statistics
    sum to zero, so the mean-weight term of the covariance numerator drops out
    and it collapses to `sum over targets of weight * (stat - mean stat)`: every
    emitted row is a self-contained share of the score and genes outside the
    regulon contribute exactly zero. Targets are ranked by that share oriented to
    the sign of the source score, so rank 1 is the gene most responsible for the
    reported activity and a repressed target (weight < 0) that moves down
    contributes positively.

    ULM only. MLM (PROGENy) fits every source jointly, so its scores are partial
    coefficients and this decomposition does not hold.
    """
    stat = mat.iloc[0]
    stat_centred = stat - stat.mean()
    groups = dict(list(net[net["target"].isin(stat.index)].groupby("source", sort=False)))

    frames = []
    for source in score_by_source.index:
        sub = groups.get(source)
        if sub is None:
            continue
        weight = sub["weight"].to_numpy(dtype=float)
        contribution = weight * stat_centred.loc[sub["target"]].to_numpy()
        orient = 1.0 if score_by_source[source] >= 0 else -1.0
        order = np.argsort(-orient * contribution, kind="stable")
        frames.append(
            pd.DataFrame(
                {
                    "source": source,
                    "rank": np.arange(1, order.size + 1),
                    "target": sub["target"].to_numpy()[order],
                    "weight": weight[order],
                    "stat": stat.loc[sub["target"]].to_numpy()[order],
                    "contribution": contribution[order],
                }
            )
        )
    return pd.concat(frames, ignore_index=True)
