from __future__ import annotations

from io import StringIO
import math
import urllib.parse
import urllib.request
from pathlib import Path

import matplotlib.pyplot as plt
import networkx as nx
import pandas as pd


BASE_DIR = Path(__file__).resolve().parents[2]
RESULTS_DIR = BASE_DIR / "04_Results" / "Restart_Analysis"

SPECIES = 9606
REQUIRED_SCORE = 400

LIGANDS = ["GRN", "TNF", "HMGB1"]
RECEPTORS = ["SORT1", "TNFRSF1A", "TNFRSF1B", "TLR4"]
KINASE_HUBS = ["AKT1", "SRC", "MAPK1", "MAPK3", "PIK3CA", "PIK3R1", "MTOR", "RICTOR", "EGFR"]
CYTOSKELETON = ["ACTB", "CDC42", "RHOA", "TJP1", "CLDN11", "GJA1"]
MITOCHONDRIA = ["CYCS", "CS", "ACO2", "ATP5F1A", "BAX", "BAK1", "BID"]

GENE_GROUPS = {
    "Ligand": LIGANDS,
    "Receptor": RECEPTORS,
    "Bridge hub": KINASE_HUBS,
    "Cytoskeleton": CYTOSKELETON,
    "Mitochondria": MITOCHONDRIA,
}

GROUP_COLORS = {
    "Ligand": "#2A9D8F",
    "Receptor": "#E9C46A",
    "Bridge hub": "#E76F51",
    "Cytoskeleton": "#457B9D",
    "Mitochondria": "#6D597A",
    "Other": "#A8A8A8",
}

GROUP_X = {
    "Ligand": -2.2,
    "Receptor": -1.1,
    "Bridge hub": 0.0,
    "Cytoskeleton": 1.15,
    "Mitochondria": 2.25,
    "Other": 3.0,
}


def post_string_api(endpoint: str, genes: list[str]) -> pd.DataFrame:
    url = f"https://string-db.org/api/json/{endpoint}"
    payload = urllib.parse.urlencode(
        {
            "identifiers": "\r".join(genes),
            "species": SPECIES,
            "required_score": REQUIRED_SCORE,
            "network_type": "functional",
            "caller_identity": "codex_figure5_cross_space_ppi",
        }
    ).encode("utf-8")
    req = urllib.request.Request(url, data=payload, method="POST")
    with urllib.request.urlopen(req, timeout=90) as resp:
        raw = resp.read().decode("utf-8")
    df = pd.read_json(StringIO(raw))
    if df.empty:
        raise RuntimeError("STRING returned no interactions for the Figure 5 candidate pool.")
    keep_cols = [
        "preferredName_A",
        "preferredName_B",
        "score",
        "nscore",
        "fscore",
        "pscore",
        "ascore",
        "escore",
        "dscore",
        "tscore",
    ]
    keep_cols = [c for c in keep_cols if c in df.columns]
    return df[keep_cols].copy()


def gene_group(gene: str) -> str:
    for group, genes in GENE_GROUPS.items():
        if gene in genes:
            return group
    return "Other"


def evidence_label(row: pd.Series) -> str:
    escore = float(row.get("escore", 0) or 0)
    dscore = float(row.get("dscore", 0) or 0)
    tscore = float(row.get("tscore", 0) or 0)
    if escore > 0 or dscore > 0:
        return "experimental/database-supported"
    if tscore > 0:
        return "text-mining-dominant"
    return "functional-association"


def build_graph(network_df: pd.DataFrame) -> nx.Graph:
    g = nx.Graph()
    for _, row in network_df.iterrows():
        a = row["preferredName_A"]
        b = row["preferredName_B"]
        score = float(row["score"])
        g.add_edge(
            a,
            b,
            weight=score,
            distance=1 - score,
            evidence_class=evidence_label(row),
            escore=float(row.get("escore", 0) or 0),
            dscore=float(row.get("dscore", 0) or 0),
            tscore=float(row.get("tscore", 0) or 0),
        )
    return g


def summarize_nodes(g: nx.Graph) -> pd.DataFrame:
    degree = dict(g.degree())
    weighted_degree = dict(g.degree(weight="weight"))
    betweenness = nx.betweenness_centrality(g, weight="distance")
    rows = []
    for node in sorted(g.nodes()):
        rows.append(
            {
                "gene": node,
                "group": gene_group(node),
                "degree": degree.get(node, 0),
                "weighted_degree": round(weighted_degree.get(node, 0), 4),
                "betweenness": round(betweenness.get(node, 0), 6),
            }
        )
    return pd.DataFrame(rows).sort_values(
        ["betweenness", "weighted_degree", "degree", "gene"],
        ascending=[False, False, False, True],
    )


def collect_shortest_paths(g: nx.Graph) -> pd.DataFrame:
    starts = [gene for gene in RECEPTORS if gene in g.nodes]
    ends = [gene for gene in (CYTOSKELETON + MITOCHONDRIA) if gene in g.nodes]
    rows = []
    for start in starts:
        for end in ends:
            if not nx.has_path(g, start, end):
                continue
            path = nx.shortest_path(g, start, end, weight="distance")
            edge_scores = [g[u][v]["weight"] for u, v in zip(path[:-1], path[1:])]
            evidence = [g[u][v]["evidence_class"] for u, v in zip(path[:-1], path[1:])]
            rows.append(
                {
                    "start": start,
                    "end": end,
                    "steps": len(path) - 1,
                    "path": " -> ".join(path),
                    "min_edge_score": round(min(edge_scores), 3),
                    "mean_edge_score": round(sum(edge_scores) / len(edge_scores), 3),
                    "path_contains_bridge_hub": any(node in KINASE_HUBS for node in path[1:-1]),
                    "evidence_classes": "; ".join(evidence),
                }
            )
    return pd.DataFrame(rows).sort_values(
        ["steps", "min_edge_score", "mean_edge_score", "start", "end"],
        ascending=[True, False, False, True, True],
    )


def induced_path_graph(g: nx.Graph, shortest_paths: pd.DataFrame) -> nx.Graph:
    keep_nodes = set(LIGANDS)
    for path in shortest_paths["path"]:
        keep_nodes.update(path.split(" -> "))
    keep_nodes = {node for node in keep_nodes if node in g.nodes}
    return g.subgraph(sorted(keep_nodes)).copy()


def layout_by_group(node_df: pd.DataFrame) -> dict[str, tuple[float, float]]:
    pos: dict[str, tuple[float, float]] = {}
    for group, sub_df in node_df.groupby("group", sort=False):
        sub_df = sub_df.sort_values(
            ["betweenness", "weighted_degree", "degree", "gene"],
            ascending=[False, False, False, True],
        ).reset_index(drop=True)
        n = len(sub_df)
        if n == 1:
            y_coords = [0.0]
        else:
            y_coords = [2.3 - (4.6 * idx / (n - 1)) for idx in range(n)]
        for idx, row in sub_df.iterrows():
            pos[row["gene"]] = (GROUP_X.get(group, GROUP_X["Other"]), y_coords[idx])
    return pos


def draw_network(g: nx.Graph, node_df: pd.DataFrame, out_prefix: Path) -> None:
    fig, ax = plt.subplots(figsize=(12.5, 8.2))
    pos = layout_by_group(node_df)
    node_lookup = node_df.set_index("gene")

    edge_widths = [1.2 + 4.5 * g[u][v]["weight"] for u, v in g.edges()]
    edge_colors = []
    for u, v in g.edges():
        label = g[u][v]["evidence_class"]
        if label == "experimental/database-supported":
            edge_colors.append("#4D4D4D")
        elif label == "text-mining-dominant":
            edge_colors.append("#BDBDBD")
        else:
            edge_colors.append("#8C8C8C")

    nx.draw_networkx_edges(
        g,
        pos,
        ax=ax,
        width=edge_widths,
        edge_color=edge_colors,
        alpha=0.55,
    )

    for group in ["Ligand", "Receptor", "Bridge hub", "Cytoskeleton", "Mitochondria", "Other"]:
        nodes = [node for node in g.nodes if gene_group(node) == group]
        if not nodes:
            continue
        nx.draw_networkx_nodes(
            g,
            pos,
            nodelist=nodes,
            node_color=GROUP_COLORS[group],
            node_size=[
                800 + 1600 * math.sqrt(max(node_lookup.loc[node, "weighted_degree"], 0.1))
                for node in nodes
            ],
            edgecolors="black",
            linewidths=0.9,
            alpha=0.96,
            ax=ax,
        )

    for node, (x, y) in pos.items():
        ax.text(
            x,
            y,
            node,
            ha="center",
            va="center",
            fontsize=10.5,
            fontweight="bold",
            bbox=dict(boxstyle="round,pad=0.22", facecolor="white", edgecolor="none", alpha=0.74),
        )

    for group, x in GROUP_X.items():
        if group == "Other":
            continue
        ax.text(
            x,
            2.95,
            group,
            ha="center",
            va="center",
            fontsize=12,
            fontweight="bold",
            color=GROUP_COLORS[group],
        )

    ax.text(
        0,
        3.45,
        "Figure 5. Cross-space receptor-to-effector STRING bridge network",
        ha="center",
        va="center",
        fontsize=18,
        fontweight="bold",
    )
    ax.text(
        0,
        3.1,
        "Dark edges: experimental/database support; light edges: text-mining or functional association",
        ha="center",
        va="center",
        fontsize=10,
        color="#4D4D4D",
    )
    ax.axis("off")
    plt.tight_layout()
    fig.savefig(out_prefix.with_suffix(".pdf"))
    fig.savefig(out_prefix.with_suffix(".png"), dpi=320)
    plt.close(fig)


def main() -> None:
    RESULTS_DIR.mkdir(parents=True, exist_ok=True)
    candidate_pool = []
    for genes in GENE_GROUPS.values():
        candidate_pool.extend(genes)
    candidate_pool = list(dict.fromkeys(candidate_pool))

    network_df = post_string_api("network", candidate_pool)
    network_df["evidence_class"] = network_df.apply(evidence_label, axis=1)
    network_df.to_csv(RESULTS_DIR / "Figure5_CrossSpace_STRING_Interactions.csv", index=False)

    g = build_graph(network_df)
    node_df = summarize_nodes(g)
    node_df.to_csv(RESULTS_DIR / "Figure5_CrossSpace_NodeSummary.csv", index=False)

    shortest_paths = collect_shortest_paths(g)
    shortest_paths.to_csv(RESULTS_DIR / "Figure5_CrossSpace_ShortestPaths.csv", index=False)

    plot_graph = induced_path_graph(g, shortest_paths)
    plot_node_df = summarize_nodes(plot_graph)
    plot_node_df.to_csv(RESULTS_DIR / "Figure5_CrossSpace_PlotNodeSummary.csv", index=False)
    draw_network(plot_graph, plot_node_df, RESULTS_DIR / "Figure_5_CrossSpace_PPI")

    print("Figure 5 cross-space PPI network saved.")
    print("Top hubs:")
    print(node_df.head(10).to_string(index=False))
    print("\nShortest receptor-to-effector paths:")
    print(shortest_paths.head(20).to_string(index=False))


if __name__ == "__main__":
    main()
