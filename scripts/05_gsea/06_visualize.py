#!/usr/bin/env python3
"""
06_visualize.py
---------------
Generates all figures. Gracefully skips any panel whose input file is missing.

Figures saved to outputs/figures/:
  {label}_fisher_heatmap.pdf        cNMF × eRegulon enrichment matrix
  focal_tf_dotplot.pdf              signature overlap dot plot
  {label}_tf_network.pdf            TF co-regulation network
  elf3_triangulation_{label}.pdf    ELF3 epithelial triangulation
  etv_dc_bias_{label}.pdf           ETV3/ETV6 DC-bias per program

"""

import logging
from pathlib import Path

import matplotlib
import numpy as np
import pandas as pd

matplotlib.use("Agg")
import matplotlib.patches as mpatches
import matplotlib.pyplot as plt
import networkx as nx
import seaborn as sns
from config import (
    AJHG_RC,
    BAR_AREA_IN,
    CONTEXT,
    ENRICHR_LIB_STYLE,
    FIG_HEIGHT_IN,
    FOCAL_TFS,
    MAX_TERM_CHARS,
    MIN_WIDTH_IN,
    OTHER_LIB_CLR,
    OUT_DIR,
    TOP_N_TERMS,
    setup_logging,
)
from scipy.cluster.hierarchy import leaves_list, linkage
from scipy.spatial.distance import pdist

log = setup_logging(__name__)

PROC    = OUT_DIR / "processed"
OVERLAP = OUT_DIR / "overlap"
NET     = OUT_DIR / "network"
FOC     = OUT_DIR / "focused"
OUT_FIG = OUT_DIR / "figures"
OUT_FIG.mkdir(parents=True, exist_ok=True)

FOCAL_CLR = {"ELF3": "#E74C3C", "ETV3": "#3498DB", "ETV6": "#2ECC71", "KLF5": "#9B59B6"}


def save(name: str, tight: bool = True):
    """tight=False keeps the exact figsize (needed for fixed journal widths)."""
    p = OUT_FIG / name
    if tight:
        plt.savefig(p, dpi=300, bbox_inches="tight")
    else:
        plt.savefig(p, dpi=300)
    plt.close("all")
    log.info(f"  → {p}")


# ── 1. Fisher/overlap heatmap ─────────────────────────────────────────────

def plot_fisher_heatmap(label: str):
    path = OVERLAP / f"{label}_fisher_matrix.tsv"
    if not path.exists():
        log.warning(f"  {path.name} not found, skipping heatmap."); return

    mat = pd.read_csv(path, sep="\t", index_col=0).fillna(0)
    if mat.empty: return

    # Keep focal-TF columns + top variable others
    focal_cols = [c for c in mat.columns if any(tf in c for tf in FOCAL_TFS)]
    other_cols = [c for c in mat.columns if c not in focal_cols]
    top_other  = (mat[other_cols].abs().max(axis=0)
                  .nlargest(min(40, len(other_cols))).index.tolist()
                  if other_cols else [])
    sub = mat[focal_cols + top_other]

    # Hierarchical clustering
    try:
        row_ord = leaves_list(linkage(pdist(sub.values,   "euclidean"), "ward"))
        col_ord = leaves_list(linkage(pdist(sub.values.T, "euclidean"), "ward"))
        sub = sub.iloc[row_ord, col_ord]
    except Exception:
        pass

    figw = max(14, len(sub.columns) * 0.22)
    figh = max(6,  len(sub.index)   * 0.35)
    fig, ax = plt.subplots(figsize=(figw, figh))

    sns.heatmap(
        sub, ax=ax, cmap="RdBu_r", center=0, vmin=-6, vmax=6,
        linewidths=0.0, xticklabels=True, yticklabels=True,
        cbar_kws={"label": "signed −log₁₀(FDR)", "shrink": 0.4},
    )
    ax.set_title(f"cNMF Programs × eRegulon Enrichment  [{label}]",
                 fontsize=12, fontweight="bold", pad=10)
    ax.tick_params(axis="x", labelsize=5.5, rotation=90)
    ax.tick_params(axis="y", labelsize=7)

    # Box focal-TF columns
    for i, col in enumerate(sub.columns):
        for tf, clr in FOCAL_CLR.items():
            if tf in col:
                ax.add_patch(mpatches.Rectangle(
                    (i, 0), 1, len(sub), fill=False,
                    edgecolor=clr, lw=2.0, clip_on=False))

    plt.tight_layout()
    save(f"{label}_fisher_heatmap.pdf")


# ── 2. Focal TF signature dot plot ────────────────────────────────────────

def plot_dotplot():
    frames = []
    for f in [FOC / "elf3_epithelial_profile.tsv",
              FOC / "klf5_epithelial_profile.tsv",
              FOC / "etv3_etv6_dc_mac_profile.tsv"]:
        if f.exists():
            frames.append(pd.read_csv(f, sep="\t"))
    if not frames:
        log.warning("  No profile TSVs found, skipping dot plot."); return

    df = pd.concat(frames, ignore_index=True)
    df = df[df["query"].str.contains("|".join(FOCAL_TFS), regex=True)]
    if df.empty: return

    df["-log10_fdr"] = df["-log10_fdr"].clip(upper=10)
    queries = df["query"].unique()
    sigs    = df["signature"].unique()
    q_idx   = {q: i for i, q in enumerate(queries)}
    s_idx   = {s: i for i, s in enumerate(sigs)}

    fig, ax = plt.subplots(figsize=(max(7, len(sigs) * 1.5),
                                    max(5, len(queries) * 0.55)))
    sc = ax.scatter(
        [s_idx[s] for s in df["signature"]],
        [q_idx[q] for q in df["query"]],
        s=df["-log10_fdr"] * 22,
        c=df["fold_enrichment"],
        cmap="RdYlGn", vmin=0, vmax=6,
        alpha=0.85, edgecolors="grey", linewidths=0.4,
    )
    plt.colorbar(sc, ax=ax, label="Fold Enrichment", shrink=0.6)

    ax.set_xticks(range(len(sigs)))
    ax.set_xticklabels(sigs, rotation=40, ha="right", fontsize=9)
    ax.set_yticks(range(len(queries)))
    ax.set_yticklabels(queries, fontsize=8)
    ax.set_title("Focal TF Regulons × Biological Signatures",
                 fontsize=11, fontweight="bold")

    for sz in [2, 5, 8]:
        ax.scatter([], [], c="grey", s=sz * 22, alpha=0.7,
                   label=f"−log₁₀(FDR)={sz}")
    ax.legend(title="Dot size", bbox_to_anchor=(1.18, 1), loc="upper left",
              fontsize=8, frameon=False)
    plt.tight_layout()
    save(f"focal_tf_dotplot_{'_'.join(FOCAL_TFS)}.pdf")


# ── 3. TF co-regulation network ───────────────────────────────────────────

def plot_network(label: str):
    ep  = NET / f"{label}_tf_edges.tsv"
    np_ = NET / f"{label}_tf_nodes.tsv"
    if not ep.exists() or not np_.exists():
        log.warning(f"  Network files missing for {label}."); return

    edges = pd.read_csv(ep,  sep="\t")
    nodes = pd.read_csv(np_, sep="\t")

    # Keep top 250 edges by weight for readability
    edges = edges.nlargest(250, "weight")
    G = nx.from_pandas_edgelist(edges, "source", "target", edge_attr=["weight"])
    if G.number_of_nodes() == 0: return

    comm_map = dict(zip(nodes["id"], nodes["community"]))
    n_comm   = nodes["community"].nunique()
    palette  = sns.color_palette("tab20", n_colors=max(n_comm, 1))
    c_clr    = {c: palette[i % len(palette)]
                for i, c in enumerate(nodes["community"].unique())}

    node_clr = ["red" if n in FOCAL_TFS
                else c_clr.get(comm_map.get(n, -1), "#BDC3C7")
                for n in G.nodes]
    node_sz  = [700 if n in FOCAL_TFS else max(40, G.degree(n) * 12)
                for n in G.nodes]
    edge_w   = [G[u][v].get("weight", 1) / max(edges["weight"].max(), 1) * 3
                for u, v in G.edges]

    pos = nx.spring_layout(G, weight="weight", k=0.6, seed=42, iterations=60)

    fig, ax = plt.subplots(figsize=(13, 11))
    nx.draw_networkx_edges(G, pos, ax=ax, alpha=0.2,
                           width=edge_w, edge_color="#7F8C8D")
    nx.draw_networkx_nodes(G, pos, ax=ax, node_color=node_clr,
                           node_size=node_sz, alpha=0.88)

    top_degree = sorted(G.degree, key=lambda x: x[1], reverse=True)[:12]
    label_set  = set(FOCAL_TFS) | {n for n, _ in top_degree}
    nx.draw_networkx_labels(
        G, pos, labels={n: n for n in G.nodes if n in label_set},
        ax=ax, font_size=7, font_weight="bold"
    )

    ax.set_title(
        f"TF Co-regulation Network  [{label}]\n"
        f"Edge weight = shared target genes | Red = focal TFs",
        fontsize=11, fontweight="bold"
    )
    ax.axis("off")
    plt.tight_layout()
    save(f"{label}_tf_network.pdf")


# ── 4. ELF3 epithelial triangulation ─────────────────────────────────────

def plot_elf3_triangulation(label: str):
    path = FOC / "elf3_triangulation.tsv"
    if not path.exists(): return

    df  = pd.read_csv(path, sep="\t")
    sub = df[df["label"] == label].nlargest(15, "elf3_FE")
    if sub.empty: return

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(12, 5), sharey=True)

    for ax, col, clr, title in [
        (ax1, "elf3_FE", "#E74C3C", "ELF3 Regulon FE"),
        (ax2, "epi_FE",  "#27AE60", "Epithelial Signature FE"),
    ]:
        bars = ax.barh(sub["program"], sub[col], color=clr, alpha=0.8)
        ax.axvline(1, color="black", lw=0.8, ls="--")
        ax.set_xlabel("Fold Enrichment", fontsize=9)
        ax.set_title(title, fontsize=10, fontweight="bold")
        ax.invert_yaxis()
        # Highlight dual-significant programs with gold border
        for bar, (_, row) in zip(bars, sub.iterrows()):
            if row.get("both_sig", False):
                bar.set_edgecolor("gold")
                bar.set_linewidth(2.5)

    fig.suptitle(
        f"ELF3 Epithelial Triangulation  [{label}]\n"
        f"Gold border = significant in BOTH ELF3 regulon AND epithelial markers",
        fontsize=10, fontweight="bold"
    )
    plt.tight_layout()
    save(f"elf3_triangulation_{label}.pdf")


# ── 4b. KLF5 epithelial triangulation ────────────────────────────────────

def plot_klf5_triangulation(label: str):
    path = FOC / "klf5_triangulation.tsv"
    if not path.exists(): return

    df  = pd.read_csv(path, sep="\t")
    sub = df[df["label"] == label].nlargest(15, "klf5_FE")
    if sub.empty: return

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(12, 5), sharey=True)

    for ax, col, clr, title in [
        (ax1, "klf5_FE", "#9B59B6", "KLF5 Regulon FE"),
        (ax2, "epi_FE",  "#27AE60", "Epithelial Signature FE"),
    ]:
        bars = ax.barh(sub["program"], sub[col], color=clr, alpha=0.8)
        ax.axvline(1, color="black", lw=0.8, ls="--")
        ax.set_xlabel("Fold Enrichment", fontsize=9)
        ax.set_title(title, fontsize=10, fontweight="bold")
        ax.invert_yaxis()
        for bar, (_, row) in zip(bars, sub.iterrows()):
            if row.get("both_sig", False):
                bar.set_edgecolor("gold")
                bar.set_linewidth(2.5)

    fig.suptitle(
        f"KLF5 Epithelial Triangulation  [{label}]\n"
        f"Gold border = significant in BOTH KLF5 regulon AND epithelial markers",
        fontsize=10, fontweight="bold"
    )
    plt.tight_layout()
    save(f"klf5_triangulation_{label}.pdf")


# ── 5. ETV DC-bias bar chart ──────────────────────────────────────────────

def plot_etv_dc_bias(label: str):
    path = FOC / f"{label}_etv_triangulation.tsv"
    if not path.exists(): return

    df = pd.read_csv(path, sep="\t").sort_values("dc_bias")
    if df.empty: return

    fig, ax = plt.subplots(figsize=(8, max(5, len(df) * 0.28)))
    clrs = ["#3498DB" if x > 0 else "#E67E22" for x in df["dc_bias"]]
    ax.barh(df["program"], df["dc_bias"], color=clrs, alpha=0.85)
    ax.axvline(0, color="black", lw=1)
    ax.set_xlabel("DC Bias Score  (+1 = DC, −1 = Macrophage)", fontsize=9)
    ax.set_title(
        f"cNMF Program Lineage Bias  [{label}]\n"
        f"Blue = DC-biased | Orange = Macrophage-biased",
        fontsize=10, fontweight="bold"
    )

    # Annotate ETV3/ETV6 FE on each bar
    prog_list = df["program"].tolist()
    for _, row in df.iterrows():
        prog_y = prog_list.index(row["program"])
        txt = []
        for tf in ["ETV3", "ETV6"]:
            fe = row.get(f"{tf}_FE", np.nan)
            if not np.isnan(fe):
                txt.append(f"{tf} FE={fe:.1f}")
        if txt:
            ax.text(row["dc_bias"] + 0.01, prog_y,
                    "  ".join(txt), va="center", fontsize=5.5, color="#2C3E50")

    plt.tight_layout()
    save(f"etv_dc_bias_{label}.pdf")


# ── 6. Enrichr top-terms bar chart (per focal TF) ────────────────────────

def _truncate(s: str, n: int = MAX_TERM_CHARS) -> str:
    return s if len(s) <= n else s[: n - 1].rstrip() + "…"


def plot_enrichr_focal(label: str):
    """
    One figure per focal TF (fixed height FIG_HEIGHT_IN): activated and
    repressed panels side by side, plus a shared library legend that is
    identical for every TF and every run. Directions with no enriched
    terms are omitted.
    """
    path = OUT_DIR / "enrichment" / f"{label}_enrichr.tsv"
    if not path.exists():
        log.warning(f"  {path.name} not found, skipping Enrichr bar chart.")
        return

    df = pd.read_csv(path, sep="\t")
    if df.empty:
        return

    # Query names look like "<label>__TF_ELF3_activated"
    ext = df["query"].str.extract(
        r"__TF_(" + "|".join(FOCAL_TFS) + r")_(activated|repressed)$"
    )
    df["tf"], df["direction"] = ext[0], ext[1]
    df = df.dropna(subset=["tf"])
    if df.empty:
        log.warning(f"  No focal-TF rows in {path.name}")
        return

    # Legend always lists ALL libraries in fixed order → consistent across panels
    legend_handles = [mpatches.Patch(color=c, label=name)
                      for name, c in ENRICHR_LIB_STYLE.values()]
    fdr_line = -np.log10(0.05)

    for tf in FOCAL_TFS:
        tf_df = df[df["tf"] == tf]
        if tf_df.empty:
            log.warning(f"  No Enrichr rows for {tf}, skipping.")
            continue

        panels = []
        for direction in ["activated", "repressed"]:
            sub = (tf_df[tf_df["direction"] == direction]
                   .sort_values("-log10_fdr", ascending=False)
                   .drop_duplicates("term")
                   .head(TOP_N_TERMS))
            # Skip directions with no term passing FDR < 0.05
            if sub.empty or not (sub["-log10_fdr"] >= fdr_line).any():
                log.info(f"  {tf}_{direction}: no enriched terms, panel omitted.")
                continue
            panels.append((direction, sub))

        if not panels:
            log.warning(f"  {tf}: no enriched terms in either direction, skipping figure.")
            continue

        n_panels = len(panels)                           # 1 or 2
        max_bars = max(len(s) for _, s in panels)        # same bar thickness in both panels

        # Height is fixed; width = sum over panels of (label width + bar area).
        # Label width ≈ 0.042 in per character at 6 pt Arial.
        width = 0.0
        for _, s in panels:
            longest = max((len(_truncate(t)) for t in s["term"]), default=10)
            width  += 0.042 * longest + BAR_AREA_IN + 0.3
        width = max(MIN_WIDTH_IN, width)

        with plt.rc_context(AJHG_RC):
            # Panels side by side (top row); legend spans the bottom row
            fig = plt.figure(figsize=(width, FIG_HEIGHT_IN), layout="constrained")
            gs  = fig.add_gridspec(2, n_panels, height_ratios=[1, 0.12])
            axes = [fig.add_subplot(gs[0, i]) for i in range(n_panels)]
            leg_ax = fig.add_subplot(gs[1, :])

            for ax, (direction, sub) in zip(axes, panels):
                ax.set_title(f"{tf}_{direction}", loc="left", fontweight="bold")
                clrs = [ENRICHR_LIB_STYLE.get(l, (l, OTHER_LIB_CLR))[1]
                        for l in sub["library"]]
                ax.barh(range(len(sub)), sub["-log10_fdr"],
                        color=clrs, height=0.75, linewidth=0)
                ax.set_yticks(range(len(sub)))
                ax.set_yticklabels([_truncate(t) for t in sub["term"]])
                ax.set_ylim(max_bars - 0.5, -0.5)        # top-aligned, equal bar height
                ax.axvline(fdr_line, color="black", lw=0.5, ls="--")
                ax.set_xlim(left=0)
                ax.spines[["top", "right"]].set_visible(False)
                ax.set_xlabel(r"$-\log_{10}$(FDR)")

            # Shared legend: bottom row is an empty spacer; the legend is
            # centred on the full figure width so it never clips.
            # One line if the figure is wide enough, otherwise two.
            leg_ax.axis("off")
            fig.legend(handles=legend_handles, loc="lower center",
                       bbox_to_anchor=(0.5, 0.01),
                       ncol=6 if width >= 5.5 else 3,
                       frameon=False, handlelength=0.8, handleheight=0.8,
                       handletextpad=0.4, columnspacing=0.8,
                       borderaxespad=0)

            save(f"{label}_enrichr_{tf}.pdf", tight=False)

# ── 8. Enrichr term heatmap — focal TFs × top terms ─────────────────────

def plot_enrichr_heatmap(label: str):
    path = OUT_DIR / "enrichment" / f"{label}_enrichr.tsv"
    if not path.exists():
        return

    df = pd.read_csv(path, sep="\t")
    if df.empty:
        return

    df = df[df["query"].str.contains("|".join(FOCAL_TFS), regex=True)]
    if df.empty:
        return

    # Clean up query label for display
    df["tf_dir"] = (df["query"]
                    .str.extract(r"__(TF_(?:" + "|".join(FOCAL_TFS) + r")_\w+)$")[0]
                    .str.replace("TF_", "", regex=False))

    # Select top 30 terms globally (by max -log10_fdr across all focal TFs)
    top_terms = (df.groupby("term")["-log10_fdr"]
                   .max()
                   .nlargest(30)
                   .index.tolist())

    sub = df[df["term"].isin(top_terms)]
    if sub.empty:
        return

    mat = (sub.pivot_table(index="term", columns="tf_dir",
                           values="-log10_fdr", aggfunc="max")
              .fillna(0)
              .reindex(top_terms))   # preserve sorted order

    fig, ax = plt.subplots(figsize=(max(6, len(mat.columns) * 1.8),
                                    max(8, len(mat.index) * 0.42)))
    sns.heatmap(
        mat, ax=ax, cmap="YlOrRd", linewidths=0.3,
        cbar_kws={"label": "−log₁₀(FDR)", "shrink": 0.5},
        annot=True, fmt=".1f", annot_kws={"size": 7},
    )
    ax.set_title(
        f"Enrichr Top Terms — Focal TF Regulons  [{label}]",
        fontsize=11, fontweight="bold", pad=10
    )
    ax.tick_params(axis="x", labelsize=9, rotation=35)
    ax.tick_params(axis="y", labelsize=8)
    ax.set_ylabel("")
    plt.tight_layout()
    save(f"{label}_enrichr_heatmap.pdf")


# ── Main ──────────────────────────────────────────────────────────────────

def main():
    label = CONTEXT
    log.info(f"\n── Visualizing: {label} ──")
    plot_fisher_heatmap(label)
    plot_network(label)
    plot_elf3_triangulation(label)
    plot_klf5_triangulation(label)
    plot_etv_dc_bias(label)
    plot_enrichr_focal(label)
    plot_enrichr_heatmap(label)

    plot_dotplot()
    log.info("\nAll figures complete.")


if __name__ == "__main__":
    main()
