#!/usr/bin/env python3
"""
04_network_analysis.py
----------------------
Build TF co-regulation networks from filtered eRegulon triplets.

Steps:
  1. Bipartite TF → gene graph (edge weight = importance_TF2G)
  2. Project to TF–TF graph (shared target count as edge weight)
  3. Louvain community detection
  4. Characterise focal TF neighbourhood and community membership
  5. Export node/edge tables for Cytoscape

Outputs  outputs/network/:
  {label}_tf_nodes.tsv        ← import to Cytoscape as node table
  {label}_tf_edges.tsv        ← import to Cytoscape as edge table
  {label}_tf_communities.tsv
  {label}_focal_neighborhoods.tsv
"""

import logging
from collections import defaultdict
from pathlib import Path

import networkx as nx
import numpy as np
import pandas as pd
from config import CONTEXT, FOCAL_TFS, OUT_DIR, setup_logging

log = setup_logging(__name__)

PROC = OUT_DIR / "processed"
OUT_NET = OUT_DIR / "network"
OUT_NET.mkdir(parents=True, exist_ok=True)


# ── Graph builders ────────────────────────────────────────────────────────


def build_bipartite(df: pd.DataFrame) -> tuple[nx.Graph, list]:
    """Bipartite TF–gene graph; edge weight = max importance_TF2G."""
    B = nx.Graph()
    tfs = df["TF"].unique().tolist()
    genes = df["Gene"].unique().tolist()
    B.add_nodes_from(tfs, bipartite=0, node_type="TF")
    B.add_nodes_from(genes, bipartite=1, node_type="gene")

    for _, row in df.iterrows():
        tf, gene, w = row["TF"], row["Gene"], float(row["importance_TF2G"])
        if B.has_edge(tf, gene):
            B[tf][gene]["weight"] = max(B[tf][gene]["weight"], w)
        else:
            B.add_edge(
                tf,
                gene,
                weight=w,
                regulation=int(row["regulation"]),
                importance_x_rho=float(row["importance_x_rho"]),
            )

    log.info(
        f"  Bipartite: {len(tfs)} TFs × {len(genes)} genes | "
        f"{B.number_of_edges()} edges"
    )
    return B, tfs


def project_to_tf_graph(B: nx.Graph, tf_nodes: list, min_shared: int = 2) -> nx.Graph:
    """
    TF–TF graph. Edge weight = number of shared gene targets.
    Only include edges where shared targets >= min_shared.
    """
    tf_set = set(tf_nodes)
    shared = defaultdict(int)

    for gene in [n for n in B.nodes if B.nodes[n]["bipartite"] == 1]:
        tfs = [n for n in B.neighbors(gene) if n in tf_set]
        for i, tf1 in enumerate(tfs):
            for tf2 in tfs[i + 1 :]:
                shared[tuple(sorted([tf1, tf2]))] += 1

    TF_G = nx.Graph()
    TF_G.add_nodes_from(tf_nodes)
    for (tf1, tf2), w in shared.items():
        if w >= min_shared:
            TF_G.add_edge(tf1, tf2, weight=w, shared_targets=w)

    log.info(
        f"  TF–TF graph: {TF_G.number_of_nodes()} nodes | "
        f"{TF_G.number_of_edges()} edges"
    )
    return TF_G


def detect_communities(TF_G: nx.Graph) -> tuple[dict, list]:
    """Louvain community detection with greedy fallback."""
    try:
        comms = nx.community.louvain_communities(TF_G, weight="weight", seed=42)
    except Exception:
        log.warning("  Louvain unavailable, using greedy modularity.")
        comms = list(nx.community.greedy_modularity_communities(TF_G, weight="weight"))

    tf2comm = {tf: cid for cid, c in enumerate(comms) for tf in c}
    sizes = [len(c) for c in comms]
    log.info(
        f"  Communities: {len(comms)} | sizes min={min(sizes)} max={max(sizes)} "
        f"median={np.median(sizes):.0f}"
    )
    return tf2comm, comms


# ── Focal TF neighbourhood ────────────────────────────────────────────────


def focal_neighborhood(
    TF_G: nx.Graph,
    B: nx.Graph,
    tf2comm: dict,
    label: str,
) -> pd.DataFrame:
    rows = []
    for tf in FOCAL_TFS:
        if tf not in TF_G:
            log.info(f"  {tf}: absent from TF–TF graph ({label})")
            continue

        tf_genes = set(B.neighbors(tf))
        neighbors = sorted(
            TF_G.neighbors(tf),
            key=lambda n: TF_G[tf][n].get("weight", 0),
            reverse=True,
        )

        log.info(f"\n  [{label}] {tf}  (community {tf2comm.get(tf, '?')}):")
        log.info(f"    Top co-regulators: {neighbors[:8]}")

        for neigh in neighbors[:25]:
            shared_genes = tf_genes & set(B.neighbors(neigh))
            rows.append(
                {
                    "label": label,
                    "focal_tf": tf,
                    "neighbor_tf": neigh,
                    "shared_targets": TF_G[tf][neigh].get("weight", 0),
                    "n_shared_genes": len(shared_genes),
                    "shared_genes": ";".join(sorted(shared_genes)[:30]),
                    "focal_community": tf2comm.get(tf, -1),
                    "neigh_community": tf2comm.get(neigh, -1),
                    "same_community": tf2comm.get(tf, -1) == tf2comm.get(neigh, -1),
                }
            )

    df = pd.DataFrame(rows)
    if not df.empty:
        df.to_csv(OUT_NET / f"{label}_focal_neighborhoods.tsv", sep="\t", index=False)
    return df


# ── Export for Cytoscape ──────────────────────────────────────────────────


def export_cytoscape(TF_G: nx.Graph, tf2comm: dict, label: str):
    node_df = pd.DataFrame(
        [
            {
                "id": n,
                "community": tf2comm.get(n, -1),
                "degree": TF_G.degree(n),
                "weighted_degree": sum(d.get("weight", 1) for _, d in TF_G[n].items()),
                "is_focal": n in FOCAL_TFS,
            }
            for n in TF_G.nodes
        ]
    ).sort_values("weighted_degree", ascending=False)

    edge_df = pd.DataFrame(
        [
            {
                "source": u,
                "target": v,
                "shared_targets": d.get("shared_targets", 0),
                "weight": d.get("weight", 0),
            }
            for u, v, d in TF_G.edges(data=True)
        ]
    )

    node_df.to_csv(OUT_NET / f"{label}_tf_nodes.tsv", sep="\t", index=False)
    edge_df.to_csv(OUT_NET / f"{label}_tf_edges.tsv", sep="\t", index=False)
    log.info(f"  [{label}] Cytoscape tables saved.")


# ── Main ──────────────────────────────────────────────────────────────────


def main():
    label = CONTEXT
    log.info(f"\n{'─'*50}\n  Network: {label}\n{'─'*50}")
    df = pd.read_csv(PROC / "ereg_filtered.csv")

    B, tf_nodes = build_bipartite(df)
    TF_G = project_to_tf_graph(B, tf_nodes)
    tf2comm, _ = detect_communities(TF_G)

    # Community membership table
    pd.DataFrame(
        [
            {"TF": tf, "community": cid, "is_focal": tf in FOCAL_TFS}
            for tf, cid in tf2comm.items()
        ]
    ).sort_values(["community", "TF"]).to_csv(
        OUT_NET / f"{label}_tf_communities.tsv", sep="\t", index=False
    )

    focal_neighborhood(TF_G, B, tf2comm, label)
    export_cytoscape(TF_G, tf2comm, label)

    log.info("\nNetwork analysis complete.")


if __name__ == "__main__":
    main()
