#!/usr/bin/env python3
"""
05_focused_tfs.py
-----------------
Hypothesis-driven statistical analyses for three focal TFs.

HYPOTHESIS 1 — ELF3
  Does the ELF3 eRegulon participate in epithelial-associated phenotypes?
  Tests: regulon × epithelial signature overlap, Enrichr EMT/junction terms,
  triangulation to cNMF programs co-enriched for both ELF3 targets AND
  epithelial markers.

HYPOTHESIS 2 — ETV3 / ETV6
  Do these regulons drive differentiation toward DC over macrophage?
  Tests: regulon × DC/macrophage signature overlap, DC-bias score per program,
  Enrichr antigen-presentation and DC maturation terms.

CROSS-ANALYSIS
  Wholeset vs myeloid-stromal context comparison for all focal TFs.

Outputs  outputs/focused/:
  elf3_epithelial_profile.tsv
  elf3_triangulation.tsv
  etv3_etv6_dc_mac_profile.tsv
  {label}_etv_triangulation.tsv
  context_comparison.tsv
"""

import json
import logging
import time
from pathlib import Path

import gseapy as gp
import numpy as np
import pandas as pd
from config import (
    BG_SIZE,
    CONTEXT,
    DC_MAC_DATABASES,
    DC_MARKERS,
    ELF3_DATABASES,
    EPITHELIAL_MARKERS,
    FDR_THRESHOLD,
    FOCAL_TFS,
    KLF5_DATABASES,
    MACROPHAGE_MARKERS,
    OUT_DIR,
    SIGNATURES,
    setup_logging,
)
from scipy.stats import fisher_exact
from statsmodels.stats.multitest import multipletests

log = setup_logging(__name__)

PROC    = OUT_DIR / "processed"
OUT_FOC = OUT_DIR / "focused"
OUT_FOC.mkdir(parents=True, exist_ok=True)


def load_json(p: Path) -> dict:
    with open(p) as f:
        return json.load(f)


# ── Overlap engine ────────────────────────────────────────────────────────

def fisher_stats(query: list, target: list, bg: int = BG_SIZE) -> dict:
    q, t = set(query), set(target)
    a = len(q & t)
    b = len(q) - a
    c = len(t) - a
    d = max(bg - a - b - c, 0)
    _, p = fisher_exact([[a, b], [c, d]], alternative="greater")
    fe = (a / max(len(q), 1)) / (max(len(t), 1) / bg)
    return {
        "overlap_n":      a,
        "query_n":        len(q),
        "sig_n":          len(t),
        "fold_enrichment": round(fe, 3),
        "p_value":        p,
        "overlap_genes":  ";".join(sorted(q & t)),
    }


def signature_profile(genes: list, name: str) -> pd.DataFrame:
    """Fisher's exact overlap of gene list against all SIGNATURES."""
    rows = []
    for sig_name, sig_genes in SIGNATURES.items():
        r = fisher_stats(genes, sig_genes)
        r["signature"] = sig_name
        r["query"]     = name
        rows.append(r)
    df = pd.DataFrame(rows)
    _, fdr, _, _ = multipletests(df["p_value"], method="fdr_bh")
    df["fdr"]         = fdr
    df["-log10_fdr"]  = -np.log10(df["fdr"].clip(lower=1e-300))
    df["dc_vs_mac_FE"] = (
        df[df["signature"] == "DC"]["fold_enrichment"].values[0] /
        max(df[df["signature"] == "Macrophage"]["fold_enrichment"].values[0], 0.01)
        if "DC" in df["signature"].values and "Macrophage" in df["signature"].values
        else np.nan
    )
    return df


def run_enrichr(genes: list, dbs: list, name: str) -> pd.DataFrame:
    if len(genes) < 5:
        return pd.DataFrame()
    try:
        res = gp.enrichr(gene_list=genes, gene_sets=dbs,
                         organism="human", cutoff=1.0, verbose=False)
        df = res.results
        df["query_name"] = name
        time.sleep(0.5)
        return df[df["Adjusted P-value"] < FDR_THRESHOLD]
    except Exception as e:
        log.warning(f"  Enrichr failed [{name}]: {e}")
        return pd.DataFrame()


# ── ELF3: Epithelial hypothesis ───────────────────────────────────────────

def analyze_elf3(tf_sets: dict, cnmf_sets: dict):
    log.info("\n── ELF3: Epithelial hypothesis ──────────────────────────")
    profiles = []
    label = CONTEXT

    for direction in ["activated", "repressed"]:
        key   = f"ELF3_{direction}"
        genes = tf_sets.get(key, [])
        if not genes:
            log.info(f"  [{label}] {key}: absent"); continue

        log.info(f"  [{label}] {key}: {len(genes)} genes")
        prof = signature_profile(genes, f"{label}_{key}")
        prof["label"] = label
        profiles.append(prof)

        epi = prof[prof["signature"] == "Epithelial"].iloc[0]
        log.info(
            f"    Epithelial: n={epi['overlap_n']}, "
            f"FE={epi['fold_enrichment']:.2f}, FDR={epi['fdr']:.3e}"
        )

        enr = run_enrichr(genes, ELF3_DATABASES, f"ELF3_{label}_{direction}")
        if not enr.empty:
            epi_hits = enr[enr["Term"].str.contains(
                "epithelial|junction|tight|adhesion|keratin|EMT|"
                "mesenchymal|luminal|basal|morphogen|GRHL|OVOL",
                case=False, regex=True
            )]
            log.info(f"    Epithelial Enrichr terms: {len(epi_hits)}")
            enr.to_csv(OUT_FOC / f"elf3_{label}_{direction}_enrichr.tsv",
                       sep="\t", index=False)

    if profiles:
        pd.concat(profiles, ignore_index=True).to_csv(
            OUT_FOC / "elf3_epithelial_profile.tsv", sep="\t", index=False
        )

    triangulate_elf3(tf_sets, cnmf_sets)


def triangulate_elf3(tf_sets: dict, cnmf_sets: dict):
    """
    Finds programs where ELF3 regulon enrichment AND epithelial marker enrichment
    converge — strongest evidence for ELF3 driving an epithelial program.
    """
    label = CONTEXT
    elf3  = set(tf_sets.get("ELF3_activated", []))
    epi   = set(EPITHELIAL_MARKERS)
    if not elf3:
        return

    rows = []
    for prog, prog_genes in cnmf_sets.items():
        prog_set = set(prog_genes)
        elf3_ov  = fisher_stats(list(prog_set), list(elf3))
        epi_ov   = fisher_stats(list(prog_set), list(epi))
        rows.append({
            "label":            label,
            "program":          prog,
            "elf3_overlap_n":   elf3_ov["overlap_n"],
            "elf3_FE":          elf3_ov["fold_enrichment"],
            "elf3_p":           elf3_ov["p_value"],
            "epi_overlap_n":    epi_ov["overlap_n"],
            "epi_FE":           epi_ov["fold_enrichment"],
            "epi_p":            epi_ov["p_value"],
            "elf3_AND_epi_n":   len(prog_set & elf3 & epi),
            "elf3_AND_epi_genes": ";".join(sorted(prog_set & elf3 & epi)),
        })

    if not rows:
        return
    tri = pd.DataFrame(rows)
    tri["elf3_sig"] = tri["elf3_p"] < 0.05
    tri["epi_sig"]  = tri["epi_p"]  < 0.05
    tri["both_sig"] = tri["elf3_sig"] & tri["epi_sig"]
    tri.sort_values("elf3_FE", ascending=False, inplace=True)
    tri.to_csv(OUT_FOC / "elf3_triangulation.tsv", sep="\t", index=False)

    dual = tri[tri["both_sig"]]
    log.info(f"\n  ELF3 triangulation: {len(dual)} programs co-enriched for "
             f"ELF3 targets AND epithelial markers")
    if not dual.empty:
        log.info(dual[["label","program","elf3_FE","epi_FE","elf3_AND_epi_n"]].to_string())


# ── KLF5: Epithelial hypothesis ──────────────────────────────────────────

def analyze_klf5(tf_sets: dict, cnmf_sets: dict):
    log.info("\n── KLF5: Epithelial hypothesis ──────────────────────────")
    profiles = []
    label = CONTEXT

    for direction in ["activated", "repressed"]:
        key   = f"KLF5_{direction}"
        genes = tf_sets.get(key, [])
        if not genes:
            log.info(f"  [{label}] {key}: absent"); continue

        log.info(f"  [{label}] {key}: {len(genes)} genes")
        prof = signature_profile(genes, f"{label}_{key}")
        prof["label"] = label
        profiles.append(prof)

        epi = prof[prof["signature"] == "Epithelial"].iloc[0]
        log.info(
            f"    Epithelial: n={epi['overlap_n']}, "
            f"FE={epi['fold_enrichment']:.2f}, FDR={epi['fdr']:.3e}"
        )

        enr = run_enrichr(genes, KLF5_DATABASES, f"KLF5_{label}_{direction}")
        if not enr.empty:
            epi_hits = enr[enr["Term"].str.contains(
                "epithelial|junction|tight|adhesion|keratin|EMT|"
                "mesenchymal|luminal|basal|morphogen|GRHL|OVOL",
                case=False, regex=True
            )]
            log.info(f"    Epithelial Enrichr terms: {len(epi_hits)}")
            enr.to_csv(OUT_FOC / f"klf5_{label}_{direction}_enrichr.tsv",
                       sep="\t", index=False)

    if profiles:
        pd.concat(profiles, ignore_index=True).to_csv(
            OUT_FOC / "klf5_epithelial_profile.tsv", sep="\t", index=False
        )

    triangulate_klf5(tf_sets, cnmf_sets)


def triangulate_klf5(tf_sets: dict, cnmf_sets: dict):
    """
    Finds programs where KLF5 regulon enrichment AND epithelial marker enrichment
    converge — strongest evidence for KLF5 driving an epithelial program.
    """
    label = CONTEXT
    klf5  = set(tf_sets.get("KLF5_activated", []))
    epi   = set(EPITHELIAL_MARKERS)
    if not klf5:
        return

    rows = []
    for prog, prog_genes in cnmf_sets.items():
        prog_set = set(prog_genes)
        klf5_ov  = fisher_stats(list(prog_set), list(klf5))
        epi_ov   = fisher_stats(list(prog_set), list(epi))
        rows.append({
            "label":             label,
            "program":           prog,
            "klf5_overlap_n":    klf5_ov["overlap_n"],
            "klf5_FE":           klf5_ov["fold_enrichment"],
            "klf5_p":            klf5_ov["p_value"],
            "epi_overlap_n":     epi_ov["overlap_n"],
            "epi_FE":            epi_ov["fold_enrichment"],
            "epi_p":             epi_ov["p_value"],
            "klf5_AND_epi_n":    len(prog_set & klf5 & epi),
            "klf5_AND_epi_genes": ";".join(sorted(prog_set & klf5 & epi)),
        })

    if not rows:
        return
    tri = pd.DataFrame(rows)
    tri["klf5_sig"] = tri["klf5_p"] < 0.05
    tri["epi_sig"]  = tri["epi_p"]  < 0.05
    tri["both_sig"] = tri["klf5_sig"] & tri["epi_sig"]
    tri.sort_values("klf5_FE", ascending=False, inplace=True)
    tri.to_csv(OUT_FOC / "klf5_triangulation.tsv", sep="\t", index=False)

    dual = tri[tri["both_sig"]]
    log.info(f"\n  KLF5 triangulation: {len(dual)} programs co-enriched for "
             f"KLF5 targets AND epithelial markers")
    if not dual.empty:
        log.info(dual[["label","program","klf5_FE","epi_FE","klf5_AND_epi_n"]].to_string())


# ── ETV3 / ETV6: DC vs Macrophage hypothesis ─────────────────────────────

def analyze_etv(tf_sets: dict, cnmf_sets: dict):
    log.info("\n── ETV3/ETV6: DC vs Macrophage hypothesis ───────────────")
    profiles = []
    label = CONTEXT

    for tf in ["ETV3", "ETV6"]:
        for direction in ["activated", "repressed"]:
            key   = f"{tf}_{direction}"
            genes = tf_sets.get(key, [])
            if not genes:
                log.info(f"  [{label}] {key}: absent"); continue

            log.info(f"  [{label}] {key}: {len(genes)} genes")
            prof = signature_profile(genes, f"{label}_{key}")
            prof["label"] = label
            profiles.append(prof)

            dc_row  = prof[prof["signature"] == "DC"].iloc[0]
            mac_row = prof[prof["signature"] == "Macrophage"].iloc[0]
            dc_bias = (dc_row["overlap_n"] - mac_row["overlap_n"]) / \
                      (dc_row["overlap_n"] + mac_row["overlap_n"] + 1)

            log.info(
                f"    DC:  n={dc_row['overlap_n']}, FE={dc_row['fold_enrichment']:.2f}"
            )
            log.info(
                f"    Mac: n={mac_row['overlap_n']}, FE={mac_row['fold_enrichment']:.2f}"
            )
            log.info(f"    DC bias score: {dc_bias:+.3f}  (+1=DC, -1=Mac)")

            enr = run_enrichr(genes, DC_MAC_DATABASES, f"{tf}_{label}_{direction}")
            if not enr.empty:
                dc_hits  = enr[enr["Term"].str.contains(
                    "dendritic|antigen.present|cross.pres|MHC.II|cDC|pDC|IRF8|BATF3",
                    case=False, regex=True)]
                mac_hits = enr[enr["Term"].str.contains(
                    "macrophage|monocyte|phagocyt|TREM|C1Q|CSF1",
                    case=False, regex=True)]
                log.info(f"    DC Enrichr terms: {len(dc_hits)} | "
                         f"Mac Enrichr terms: {len(mac_hits)}")
                enr.to_csv(
                    OUT_FOC / f"{tf}_{label}_{direction}_enrichr.tsv",
                    sep="\t", index=False
                )

    # Triangulation: cNMF programs DC-bias score + ETV regulon enrichment
    triangulate_etv(tf_sets, cnmf_sets, label)

    if profiles:
        pd.concat(profiles, ignore_index=True).to_csv(
            OUT_FOC / "etv3_etv6_dc_mac_profile.tsv", sep="\t", index=False
        )


def triangulate_etv(tf_sets: dict, cnmf_sets: dict, label: str):
    """
    For each cNMF program:
      - Compute DC-bias score (positive = DC-enriched)
      - Compute enrichment for ETV3 and ETV6 activated regulons
    Programs with high DC-bias AND ETV enrichment support the DC-driving hypothesis.
    """
    rows = []
    for prog, prog_genes in cnmf_sets.items():
        prog_set = set(prog_genes)
        row = {"label": label, "program": prog}

        dc_ov  = fisher_stats(list(prog_set), DC_MARKERS)
        mac_ov = fisher_stats(list(prog_set), MACROPHAGE_MARKERS)
        row["dc_FE"]   = dc_ov["fold_enrichment"]
        row["mac_FE"]  = mac_ov["fold_enrichment"]
        row["dc_n"]    = dc_ov["overlap_n"]
        row["mac_n"]   = mac_ov["overlap_n"]
        row["dc_bias"] = (dc_ov["overlap_n"] - mac_ov["overlap_n"]) / \
                         (dc_ov["overlap_n"] + mac_ov["overlap_n"] + 1)
        row["dc_genes"]  = dc_ov["overlap_genes"]
        row["mac_genes"] = mac_ov["overlap_genes"]

        for tf in ["ETV3", "ETV6"]:
            etv_genes = set(tf_sets.get(f"{tf}_activated", []))
            if etv_genes:
                ov = fisher_stats(list(prog_set), list(etv_genes))
                row[f"{tf}_FE"]      = ov["fold_enrichment"]
                row[f"{tf}_p"]       = ov["p_value"]
                row[f"{tf}_overlap"] = ov["overlap_n"]
            else:
                row[f"{tf}_FE"] = row[f"{tf}_p"] = row[f"{tf}_overlap"] = np.nan

        rows.append(row)

    if not rows:
        return
    df = pd.DataFrame(rows).sort_values("dc_bias", ascending=False)
    df.to_csv(OUT_FOC / f"{label}_etv_triangulation.tsv", sep="\t", index=False)
    log.info(f"\n  [{label}] Top DC-biased programs:")
    log.info(df.head(5)[["program","dc_bias","dc_FE","mac_FE",
                          "ETV3_FE","ETV6_FE"]].to_string())


# ── Main ──────────────────────────────────────────────────────────────────

def main():
    tf_sets   = load_json(PROC / "tf_sets.json")
    cnmf_sets = load_json(PROC / "cnmf_sets.json")

    analyze_elf3(tf_sets, cnmf_sets)
    analyze_klf5(tf_sets, cnmf_sets)
    analyze_etv(tf_sets, cnmf_sets)

    log.info("\nFocused TF analysis complete.")


if __name__ == "__main__":
    main()
