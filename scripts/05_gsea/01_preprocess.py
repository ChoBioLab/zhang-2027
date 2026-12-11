#!/usr/bin/env python3
"""
01_preprocess.py
----------------
Load SCENIC+ eRegulon metadata and cNMF top-gene tables.
Apply quality filters, build gene-set dictionaries, and write
all intermediates to outputs/processed/ for downstream scripts.

Outputs:
  outputs/processed/
    ereg_filtered.csv
    eregulon_sets.json
    tf_sets.json
    cnmf_sets.json
    cnmf_ranked.json
    preprocessing_report.txt
"""

import json
import logging
from pathlib import Path

import numpy as np
import pandas as pd
from config import (
    CONTEXT,
    DIRECT_ONLY,
    FILES,
    FOCAL_TFS,
    MAX_REGULON_SIZE,
    MIN_IMPORTANCE_TF2G,
    MIN_REGULON_SIZE,
    MIN_RHO_R2G,
    OUT_DIR,
    TOP_N_CNMF,
    setup_logging,
)

log = setup_logging(__name__)

PROC = OUT_DIR / "processed"
PROC.mkdir(parents=True, exist_ok=True)


# ── Loaders ───────────────────────────────────────────────────────────────


def load_eregulon(path: Path, label: str) -> pd.DataFrame:
    df = pd.read_csv(path)
    log.info(
        f"[{label}] Loaded eRegulon: {len(df):,} triplets | "
        f"{df['TF'].nunique()} TFs | {df['Gene'].nunique():,} genes"
    )
    return df


def load_cnmf(path: Path, label: str) -> pd.DataFrame:
    """
    Expected format: index=rank (0-based), columns=program IDs, values=gene names.
    """
    df = pd.read_csv(path, index_col=0)
    df.columns = [str(c) for c in df.columns]
    log.info(
        f"[{label}] Loaded cNMF: {len(df.columns)} programs × {len(df)} rank positions"
    )
    return df


# ── Filters ───────────────────────────────────────────────────────────────


def filter_eregulon(df: pd.DataFrame, label: str) -> pd.DataFrame:
    n0 = len(df)
    df = df[df["rho_R2G"].abs() >= MIN_RHO_R2G]
    log.info(f"[{label}] |rho_R2G| >= {MIN_RHO_R2G}: {len(df):,}/{n0:,} triplets")

    df = df[df["importance_TF2G"] >= MIN_IMPORTANCE_TF2G]
    log.info(f"[{label}] importance_TF2G >= {MIN_IMPORTANCE_TF2G}: {len(df):,}")

    if DIRECT_ONLY:
        df = df[~df["is_extended"]]
        log.info(f"[{label}] direct-binding only: {len(df):,}")

    return df.reset_index(drop=True)


# ── Gene-set builders ─────────────────────────────────────────────────────


def eregulon_sets(df: pd.DataFrame) -> dict[str, list]:
    """One gene set per eRegulon_name (e.g. 'ETV6_direct_+/+')."""
    sets = {}
    for name, grp in df.groupby("eRegulon_name"):
        genes = grp["Gene"].dropna().unique().tolist()
        if MIN_REGULON_SIZE <= len(genes) <= MAX_REGULON_SIZE:
            sets[name] = genes
    log.info(f"  eRegulon sets: {len(sets)}")
    return sets


def tf_sets(df: pd.DataFrame) -> dict[str, list]:
    sets = {}
    for tf, grp in df.groupby("TF"):
        act = grp[grp["regulation"] == 1]["Gene"].dropna().unique().tolist()
        rep = grp[grp["regulation"] == -1]["Gene"].dropna().unique().tolist()
        if act:
            sets[f"{tf}_activated"] = act
        if rep:
            sets[f"{tf}_repressed"] = rep
    return sets


def cnmf_sets(df: pd.DataFrame, top_n: int = TOP_N_CNMF) -> dict[str, list]:
    """Top-N genes per program as a flat gene list."""
    return {f"prog_{p}": df[p].dropna().tolist()[:top_n] for p in df.columns}


def cnmf_ranked(df: pd.DataFrame, top_n: int = TOP_N_CNMF) -> dict[str, dict]:
    return {
        f"prog_{p}": {
            g: top_n - i for i, g in enumerate(df[p].dropna().tolist()[:top_n])
        }
        for p in df.columns
    }


# ── Focal TF summary ──────────────────────────────────────────────────────


def focal_tf_report(df: pd.DataFrame, label: str) -> list[str]:
    lines = [f"\n{'='*55}", f"  Focal TF Summary — {label}", f"{'='*55}"]
    for tf in FOCAL_TFS:
        sub = df[df["TF"] == tf]
        if sub.empty:
            lines.append(f"  {tf}: NOT FOUND")
            continue
        lines += [
            f"\n  {tf}:",
            f"    eRegulon names : {sub['eRegulon_name'].unique().tolist()}",
            f"    Unique genes   : {sub['Gene'].nunique()}",
            f"    Unique regions : {sub['Region'].nunique()}",
            f"    Activated      : {(sub['regulation']==1).sum()} triplets",
            f"    Repressed      : {(sub['regulation']==-1).sum()} triplets",
            f"    Avg importance : {sub['importance_TF2G'].mean():.3f}",
        ]
    return lines


# ── Main ──────────────────────────────────────────────────────────────────


def save_json(obj: dict, path: Path):
    with open(path, "w") as f:
        json.dump(obj, f, indent=2)
    log.info(f"  Saved → {path.name}  ({len(obj)} entries)")


def main():
    # Load
    ereg_raw = load_eregulon(FILES["ereg"], CONTEXT)
    cnmf_df  = load_cnmf(FILES["cnmf"], CONTEXT)

    # Filter
    ereg = filter_eregulon(ereg_raw, CONTEXT)
    ereg.to_csv(PROC / "ereg_filtered.csv", index=False)

    # Build and save gene sets
    artifacts = {
        "eregulon_sets": eregulon_sets(ereg),
        "tf_sets":       tf_sets(ereg),
        "cnmf_sets":     cnmf_sets(cnmf_df),
        "cnmf_ranked":   cnmf_ranked(cnmf_df),
    }
    for name, obj in artifacts.items():
        save_json(obj, PROC / f"{name}.json")

    # Report
    report_lines = focal_tf_report(ereg, CONTEXT)
    report_text  = "\n".join(report_lines)
    print(report_text)
    (PROC / "preprocessing_report.txt").write_text(report_text)
    log.info("Preprocessing complete.")


if __name__ == "__main__":
    main()
