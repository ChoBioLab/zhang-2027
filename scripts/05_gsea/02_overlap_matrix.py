#!/usr/bin/env python3
"""
02_overlap_matrix.py
--------------------
Compute enrichment between cNMF programs and eRegulon gene sets.

PRIMARY METHOD — Fisher's exact / hypergeometric overlap
  Appropriate here because we have top-100 ranked genes, not continuous spectra.
  Result: signed -log10(FDR) matrix where sign = direction of enrichment.

SECONDARY METHOD — Preranked GSEA via gseapy (exploratory)
  Uses position-based scores as a proxy for spectra weights.
  Treat as directional/qualitative; note this with only 100 genes per program.

Outputs  outputs/overlap/:
  {label}_fisher_results.tsv
  {label}_fisher_matrix.tsv      ← the "NES matrix" equivalent
  {label}_preranked_gsea.tsv     ← GSEA NES values (exploratory)
  {label}_nes_matrix.tsv
"""

import json
import logging
from itertools import product
from pathlib import Path

import gseapy as gp
import numpy as np
import pandas as pd
from config import (
    CONTEXT,
    FDR_THRESHOLD,
    FOCAL_TFS,
    MIN_REGULON_SIZE,
    N_PERMUTATIONS,
    OUT_DIR,
    setup_logging,
)
from scipy.stats import fisher_exact
from statsmodels.stats.multitest import multipletests

log = setup_logging(__name__)

PROC = OUT_DIR / "processed"
OUT_OVR = OUT_DIR / "overlap"
OUT_OVR.mkdir(parents=True, exist_ok=True)


def load_json(p: Path) -> dict:
    with open(p) as f:
        return json.load(f)


# ── Overlap engine ────────────────────────────────────────────────────────


def fisher_overlap(
    query: set, target: set, background_n: int
) -> tuple[float, float, float]:
    """
    2×2 Fisher's exact test.
    Returns (log2_fold_enrichment, odds_ratio, p_value).
    """
    a = len(query & target)
    b = len(query) - a
    c = len(target) - a
    d = background_n - a - b - c
    d = max(d, 0)

    _, p = fisher_exact([[a, b], [c, d]], alternative="greater")

    expected = len(query) * len(target) / background_n
    l2fe = np.log2((a + 1e-9) / (expected + 1e-9))
    or_ = ((a + 0.5) * (d + 0.5)) / ((b + 0.5) * (c + 0.5))

    return l2fe, or_, p


def build_fisher_matrix(
    cnmf: dict[str, list],
    ereg: dict[str, list],
    label: str,
) -> pd.DataFrame:
    """
    Pairwise Fisher's exact between every cNMF program and every eRegulon.
    Produces a signed -log10(FDR) matrix: rows = programs, cols = regulons.
    """
    bg = len(
        set(g for gs in cnmf.values() for g in gs)
        | set(g for gs in ereg.values() for g in gs)
    )
    log.info(f"  [{label}] Background: {bg} unique genes")

    progs = sorted(cnmf.keys())
    regs = [r for r in ereg if MIN_REGULON_SIZE <= len(ereg[r]) <= 2000]

    records = []
    for prog, reg in product(progs, regs):
        l2fe, or_, p = fisher_overlap(set(cnmf[prog]), set(ereg[reg]), bg)
        records.append(
            {
                "program": prog,
                "regulon": reg,
                "overlap_n": len(set(cnmf[prog]) & set(ereg[reg])),
                "prog_n": len(cnmf[prog]),
                "reg_n": len(ereg[reg]),
                "log2_FE": l2fe,
                "odds_ratio": or_,
                "pval": p,
            }
        )

    df = pd.DataFrame(records)

    # FDR correction within each program's tests
    corrected = []
    for prog, grp in df.groupby("program"):
        grp = grp.copy()
        _, fdr, _, _ = multipletests(grp["pval"], method="fdr_bh")
        grp["fdr"] = fdr
        corrected.append(grp)
    df = pd.concat(corrected).reset_index(drop=True)

    # Signed -log10(FDR): positive = enriched above expectation
    df["signed_log10_fdr"] = -np.log10(df["fdr"].clip(lower=1e-300)) * np.sign(
        df["log2_FE"]
    )

    # Pivot to matrix
    mat = df.pivot(index="program", columns="regulon", values="signed_log10_fdr")

    df.to_csv(OUT_OVR / f"{label}_fisher_results.tsv", sep="\t", index=False)
    mat.to_csv(OUT_OVR / f"{label}_fisher_matrix.tsv", sep="\t")
    log.info(
        f"  [{label}] Fisher matrix: {mat.shape[0]} programs × {mat.shape[1]} regulons"
    )

    # Quick summary for focal TFs
    for tf in FOCAL_TFS:
        tf_cols = [c for c in mat.columns if tf in c]
        if tf_cols:
            best = mat[tf_cols].max().max()
            best_prog = mat[tf_cols].max(axis=1).idxmax()
            log.info(f"    {tf}: best enrichment = {best:.2f} in {best_prog}")

    return mat, df


# ── Preranked GSEA (exploratory) ──────────────────────────────────────────


def run_preranked_gsea(
    ranked: dict[str, dict],
    gene_sets: dict[str, list],
    label: str,
) -> pd.DataFrame:
    """
    gseapy prerank using position-based scores.
    !! With only 100 genes per program, treat NES as qualitative/directional only.
    For robust quantitative NES, provide full cNMF spectra weights.
    """
    all_res = []
    for prog, rank_dict in ranked.items():
        rnk = pd.Series(rank_dict).sort_values(ascending=False)
        try:
            res = gp.prerank(
                rnk=rnk,
                gene_sets=gene_sets,
                min_size=3,
                max_size=2000,
                permutation_num=N_PERMUTATIONS,
                seed=42,
                verbose=False,
            )
            rdf = res.res2d.copy()
            rdf["program"] = prog
            all_res.append(rdf)
        except Exception as e:
            log.warning(f"    prerank failed for {prog}: {e}")

    if not all_res:
        return pd.DataFrame()

    combined = pd.concat(all_res, ignore_index=True)
    combined.to_csv(OUT_OVR / f"{label}_preranked_gsea.tsv", sep="\t", index=False)

    # NES matrix
    nes_mat = combined.pivot_table(index="program", columns="Term", values="NES")
    nes_mat.to_csv(OUT_OVR / f"{label}_nes_matrix.tsv", sep="\t")
    log.info(f"  [{label}] GSEA NES matrix: {nes_mat.shape}")
    return combined


# ── Main ──────────────────────────────────────────────────────────────────


def main():
    log.info(f"\n{'─'*50}\n  {CONTEXT}\n{'─'*50}")

    cnmf   = load_json(PROC / "cnmf_sets.json")
    ereg   = load_json(PROC / "eregulon_sets.json")
    ranked = load_json(PROC / "cnmf_ranked.json")

    build_fisher_matrix(cnmf, ereg, CONTEXT)

    log.info(f"  Running preranked GSEA — exploratory...")
    run_preranked_gsea(ranked, ereg, CONTEXT)

    log.info("\nOverlap matrix computation complete.")


if __name__ == "__main__":
    main()
