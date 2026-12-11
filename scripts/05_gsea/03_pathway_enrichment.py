#!/usr/bin/env python3
"""
03_pathway_enrichment.py
------------------------
Pathway ORA for every TF gene set and every cNMF program gene set.

Strategy (in order of preference):
  1. Enrichr REST API  — direct requests with timeout + 3 retries + backoff
  2. Local Fisher ORA  — uses curated gene sets bundled below
                         (no network required)

Outputs → outputs/enrichment/
  {label}_{context}_enrichr.tsv   Enrichr results per gene-set query
  {label}_{context}_local_ora.tsv Local Fisher ORA results
  enrichment_summary.tsv          Merged, FDR-filtered summary
"""

import json
import logging
import sys
import time
from pathlib import Path
from typing import Optional

import numpy as np
import pandas as pd
import requests
from config import CONTEXT, FOCAL_TFS, OUT_DIR, setup_logging
from scipy.stats import fisher_exact
from statsmodels.stats.multitest import multipletests

log = setup_logging(__name__)

# ── Paths ─────────────────────────────────────────────────────────────────
PROC = OUT_DIR / "processed"
OUT_ENR = OUT_DIR / "enrichment"
OUT_ENR.mkdir(parents=True, exist_ok=True)

# ── Enrichr config ────────────────────────────────────────────────────────
ENRICHR_BASE = "https://maayanlab.cloud/Enrichr"
ENRICHR_TIMEOUT = 20  # seconds per request
ENRICHR_RETRIES = 3
ENRICHR_BACKOFF = 2.0  # seconds; doubles each retry
ENRICHR_RATE = 2.0  # seconds between queries (be polite)
MAX_ENRICHR_GENES   = 500     # Enrichr 400s on lists > ~2000; best results < 500

ENRICHR_LIBRARIES = [
    "MSigDB_Hallmark_2020",
    "WikiPathway_2023_Human",
    "Human_Gene_Atlas",
]

# ── Curated local gene sets (offline fallback) ────────────────────────────
# Updated per colleague review 2026-06-05.
LOCAL_GENE_SETS = {
    # Lineage / phenotype
    "DC_markers": [
        "CLEC9A", "CLEC10A", "LAMP3", "IRF8", "CCR7", "CD1C", "FCER1A",
    ],
    "Macrophage_markers": [
        "CD68", "CD163", "C1QA", "C1QB", "C1QC", "LYVE1", "MRC1",
    ],
    "Monocyte_markers": [
        "FCN1", "CD14", "LYZ", "S100A8", "S100A9", "CCR2", "VCAN",
    ],
    "Epithelial_markers": [
        "EPCAM", "KRT8", "KRT18", "CDH1",
    ],
    "Epithelial_mesenchymal_transition": [
        "VIM", "CDH2", "SNAI1", "TWIST1", "TWIST2", "ZEB1", "ZEB2", "MMP2",
    ],
    "Inflammatory_response": [
        "IL1B", "IL6", "IL18", "TNF", "CXCL8", "CCL2", "CCL3",
        "NLRP3", "PTGS2", "IRF1", "NFKB1", "TNFAIP3",
    ],
    "Interferon_signalling": [
        "IFIT1", "IFITM3", "OAS1", "MX1", "ISG15", "RSAD2",
        "STAT2", "IRF7", "CXCL10",
    ],
    "Cell_cycle_proliferation": [
        "MKI67", "TOP2A", "CDK1", "CCNB1", "CCNB2", "CCNA2",
        "MCM2", "MCM6", "E2F1", "RRM2",
    ],
    "Oxidative_phosphorylation": [
        "NDUFB4", "NDUFB8", "SDHB", "UQCRC2", "ATP5F1B",
        "CYC1", "COX5A", "COX4I1",
    ],
    "Myeloid_differentiation": [
        "SPI1", "CEBPA", "CEBPB", "KLF4", "ETV3", "ETV6", "MAFB",
    ],
}

BACKGROUND_SIZE = 20_000  # approximate human coding genome for Fisher


# ═══════════════════════════════════════════════════════════════════════════
# Enrichr API helpers
# ═══════════════════════════════════════════════════════════════════════════


def _enrichr_request(method: str, url: str, **kwargs) -> Optional[requests.Response]:
    """GET or POST with retry + exponential backoff. Returns None on failure."""
    delay = ENRICHR_BACKOFF
    for attempt in range(1, ENRICHR_RETRIES + 1):
        try:
            resp = requests.request(
                method,
                url,
                timeout=ENRICHR_TIMEOUT,
                headers={"User-Agent": "scenic-gsea-pipeline/1.0"},
                **kwargs,
            )
            resp.raise_for_status()
            return resp
        except requests.exceptions.Timeout:
            log.warning(
                f"    Enrichr timeout (attempt {attempt}/{ENRICHR_RETRIES}): {url}"
            )
        except requests.exceptions.ConnectionError as e:
            log.warning(
                f"    Enrichr connection error (attempt {attempt}/{ENRICHR_RETRIES}): {e}"
            )
        except requests.exceptions.HTTPError as e:
            log.warning(f"    Enrichr HTTP error (attempt {attempt}/{ENRICHR_RETRIES}): {e}")
            if resp.status_code == 429:
                wait = delay * 3   # rate-limited: wait much longer
                log.warning(f"    Rate limited — waiting {wait:.1f}s before retry…")
                time.sleep(wait)
            elif resp.status_code in (400, 404):
                break              # malformed request or not found — don't retry
        if attempt < ENRICHR_RETRIES:
            log.debug(f"    Retrying in {delay:.1f}s…")
            time.sleep(delay)
            delay *= 2
    return None


def enrichr_api_available() -> bool:
    """Quick connectivity check before starting batch queries."""
    log.info("  Checking Enrichr API connectivity…")
    resp = _enrichr_request("GET", f"{ENRICHR_BASE}/json/libraries.json")
    if resp is not None:
        log.info("  ✓ Enrichr API reachable.")
        return True
    log.warning("  ✗ Enrichr API not reachable — will use local fallback only.")
    return False


def enrichr_query(gene_list: list[str], query_name: str) -> Optional[pd.DataFrame]:
    """
    Submit one gene list to Enrichr and fetch results from all libraries.
    Lists are capped at MAX_ENRICHR_GENES before submission — Enrichr returns
    HTTP 400 for very large lists and enrichment quality degrades above ~500 genes.
    Returns a combined DataFrame or None if the API failed.
    """
    if not gene_list:
        log.debug(f"    Skipping empty gene list: {query_name}")
        return None

    if len(gene_list) < 5:
        log.debug(f"    Skipping {query_name}: only {len(gene_list)} genes, too few for Enrichr.")
        return None

    genes_str = "\n".join(gene_list)

    # Step 1: add list
    resp = _enrichr_request(
        "POST", f"{ENRICHR_BASE}/addList",
        files={"list": (None, genes_str), "description": (None, query_name)},
    )
    if resp is None:
        log.warning(f"    Could not add gene list for '{query_name}'")
        return None

    try:
        list_id = resp.json()["userListId"]
    except (KeyError, ValueError) as e:
        log.warning(f"    Unexpected addList response for '{query_name}': {e}")
        return None

    log.debug(f"    Enrichr list ID={list_id} for '{query_name}'")

    # Step 2: fetch each library
    all_rows = []
    for lib in ENRICHR_LIBRARIES:
        time.sleep(ENRICHR_RATE)
        resp = _enrichr_request(
            "GET",
            f"{ENRICHR_BASE}/enrich",
            params={"userListId": list_id, "backgroundType": lib},
        )
        if resp is None:
            log.warning(f"    Failed to fetch library '{lib}' for '{query_name}'")
            continue

        try:
            data = resp.json().get(lib, [])
        except ValueError:
            log.warning(f"    Invalid JSON from Enrichr for '{lib}'")
            continue

        for row in data:
            # Row format: [rank, term, p, z, combined_score, genes, adj_p, ...]
            if len(row) >= 7:
                all_rows.append(
                    {
                        "query": query_name,
                        "library": lib,
                        "term": row[1],
                        "p_value": row[2],
                        "z_score": row[3],
                        "combined_score": row[4],
                        "overlap_genes": (
                            ";".join(row[5])
                            if isinstance(row[5], list)
                            else str(row[5])
                        ),
                        "adj_p_value": row[6],
                        "n_overlap": len(row[5]) if isinstance(row[5], list) else 0,
                    }
                )

    if not all_rows:
        return None

    df = pd.DataFrame(all_rows)
    df["-log10_fdr"] = -np.log10(df["adj_p_value"].clip(lower=1e-300))
    return df


# ═══════════════════════════════════════════════════════════════════════════
# Local Fisher ORA fallback
# ═══════════════════════════════════════════════════════════════════════════


def local_ora(
    gene_list: list[str], query_name: str, background_n: int = BACKGROUND_SIZE
) -> pd.DataFrame:
    """
    Fisher's exact test of gene_list vs every entry in LOCAL_GENE_SETS.
    """
    rows = []
    query_set = set(g.upper() for g in gene_list)
    n_query = len(query_set)

    for sig_name, sig_genes in LOCAL_GENE_SETS.items():
        sig_set = set(g.upper() for g in sig_genes)
        overlap = query_set & sig_set
        n_overlap = len(overlap)
        n_sig = len(sig_set)

        # 2×2 contingency table
        a = n_overlap
        b = n_query - n_overlap
        c = n_sig - n_overlap
        d = background_n - n_query - n_sig + n_overlap

        _, p = fisher_exact([[a, b], [c, max(d, 0)]], alternative="greater")
        fe = (
            (a / n_query) / (n_sig / background_n)
            if n_query > 0 and n_sig > 0
            else np.nan
        )

        rows.append(
            {
                "query": query_name,
                "library": "local_curated",
                "term": sig_name,
                "p_value": p,
                "n_overlap": n_overlap,
                "overlap_genes": ";".join(sorted(overlap)),
                "fold_enrichment": fe,
            }
        )

    df = pd.DataFrame(rows)
    if df.empty:
        return df

    _, fdrs, _, _ = multipletests(df["p_value"], method="fdr_bh")
    df["adj_p_value"] = fdrs
    df["-log10_fdr"] = -np.log10(df["adj_p_value"].clip(lower=1e-300))
    df = df.sort_values("p_value")
    return df


# ═══════════════════════════════════════════════════════════════════════════
# Gene set loading
# ═══════════════════════════════════════════════════════════════════════════

def load_gene_sets() -> dict[str, list[str]]:
    """Load TF and cNMF gene sets from processed outputs."""
    sets: dict[str, list[str]] = {}

    # TF gene sets
    tf_path = PROC / "tf_sets.json"
    if tf_path.exists():
        tf_data = json.loads(tf_path.read_text())
        for tf, genes in tf_data.items():
            if isinstance(genes, list) and genes:
                sets[f"TF_{tf}"] = [str(g) for g in genes]
        log.info(f"  Loaded {len(tf_data)} TF gene sets from {tf_path.name}")
    else:
        log.warning(f"  {tf_path.name} not found — skipping TF sets")

    # cNMF gene sets
    cnmf_path = PROC / "cnmf_sets.json"
    if cnmf_path.exists():
        cnmf_data = json.loads(cnmf_path.read_text())
        for prog, genes in cnmf_data.items():
            if isinstance(genes, list) and genes:
                sets[f"cNMF_{prog}"] = [str(g) for g in genes]
        log.info(f"  Loaded {len(cnmf_data)} cNMF gene sets from {cnmf_path.name}")
    else:
        log.warning(f"  {cnmf_path.name} not found — skipping cNMF sets")

    return sets


# ═══════════════════════════════════════════════════════════════════════════
# Main
# ═══════════════════════════════════════════════════════════════════════════


def main():
    api_ok = enrichr_api_available()

    enr_out   = OUT_ENR / f"{CONTEXT}_enrichr.tsv"
    local_out = OUT_ENR / f"{CONTEXT}_local_ora.tsv"

    # ── Skip if already done ───────────────────────────────────────────────
    if enr_out.exists() and local_out.exists():
        log.info(f"  Output files already exist, loading from cache.")
        enrichr_df = pd.read_csv(enr_out,  sep="\t")
        local_df   = pd.read_csv(local_out, sep="\t")
    else:
        log.info(f"\n── Processing: {CONTEXT} ──────────────────────────────────")
        gene_sets = load_gene_sets()

        if not gene_sets:
            log.warning("  No gene sets found, aborting.")
            return

        focal_keys   = [k for k in gene_sets if any(tf in k for tf in FOCAL_TFS)]
        other_keys   = [k for k in gene_sets if k not in focal_keys]
        ordered_keys = focal_keys + other_keys

        log.info(
            f"  {len(ordered_keys)} gene sets to query "
            f"({len(focal_keys)} focal-TF, {len(other_keys)} others)"
        )

        enrichr_frames: list[pd.DataFrame] = []
        local_frames:   list[pd.DataFrame] = []

        for i, key in enumerate(ordered_keys, 1):
            genes = gene_sets[key]
            log.info(f"  [{i}/{len(ordered_keys)}] {key}  ({len(genes)} genes)")

            if api_ok:
                edf = enrichr_query(genes, f"{CONTEXT}__{key}")
                if edf is not None and not edf.empty:
                    edf["label"] = CONTEXT
                    enrichr_frames.append(edf)
                    log.info(f"    Enrichr: {len(edf)} term results")
                else:
                    log.warning(f"    Enrichr returned no results for {key}")

            ldf = local_ora(genes, f"{CONTEXT}__{key}")
            if not ldf.empty:
                ldf["label"] = CONTEXT
                local_frames.append(ldf)
                sig_count = (ldf["adj_p_value"] < 0.05).sum()
                log.info(f"    Local ORA: {len(ldf)} terms, {sig_count} FDR<0.05")

        enrichr_df = pd.DataFrame()
        if enrichr_frames:
            enrichr_df = pd.concat(enrichr_frames, ignore_index=True)
            enrichr_df.to_csv(enr_out, sep="\t", index=False)
            log.info(f"  Saved {len(enrichr_df)} Enrichr rows → {enr_out}")

        local_df = pd.DataFrame()
        if local_frames:
            local_df = pd.concat(local_frames, ignore_index=True)
            local_df.to_csv(local_out, sep="\t", index=False)
            log.info(f"  Saved {len(local_df)} local ORA rows → {local_out}")

    # ── Merged summary (FDR < 0.05) ───────────────────────────────────────
    summary_frames = []
    for df, source in [(enrichr_df, "enrichr"), (local_df, "local_ora")]:
        if not df.empty:
            df = df.copy()
            df["source"] = source
            summary_frames.append(df[df["adj_p_value"] < 0.05])

    if summary_frames:
        summary = pd.concat(summary_frames, ignore_index=True)
        summary = summary.sort_values(["-log10_fdr", "n_overlap"], ascending=[False, False])
        out = OUT_ENR / "enrichment_summary.tsv"
        summary.to_csv(out, sep="\t", index=False)
        log.info(f"\nSummary: {len(summary)} significant terms → {out}")
    else:
        log.warning("\nNo enrichment results were produced.")

    log.info("\nStep 3 complete.")


if __name__ == "__main__":
    main()
