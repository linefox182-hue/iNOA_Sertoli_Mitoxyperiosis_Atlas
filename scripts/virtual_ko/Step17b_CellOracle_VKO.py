#!/usr/bin/env python3
from __future__ import annotations

import argparse
import json
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import scipy.io
from anndata import AnnData


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description="Run CellOracle virtual knockout on the current Sertoli model.")
    parser.add_argument("--input-dir", required=True, help="Directory with Step17 export files.")
    parser.add_argument("--outdir", required=True, help="Output directory for CellOracle results.")
    parser.add_argument("--cluster-col", default="cluster_label")
    parser.add_argument("--embedding-key", default="X_umap")
    parser.add_argument("--alpha", type=float, default=10.0)
    parser.add_argument("--bagging-number", type=int, default=20)
    parser.add_argument("--n-neighbors", type=int, default=200)
    parser.add_argument("--knn-k", type=int, default=25)
    parser.add_argument("--n-pca-dims", type=int, default=30)
    parser.add_argument("--perturb-gene", default="AKT1")
    return parser.parse_args()


def read_lines(path: Path) -> list[str]:
    return [line.strip() for line in path.read_text().splitlines() if line.strip()]


def load_adata(input_dir: Path, embedding_key: str) -> AnnData:
    counts = scipy.io.mmread(input_dir / "Step17_CellOracle_Counts.mtx").tocsr()
    genes = read_lines(input_dir / "Step17_CellOracle_Genes.txt")
    cells = read_lines(input_dir / "Step17_CellOracle_Barcodes.txt")
    meta = pd.read_csv(input_dir / "Step17_CellOracle_Metadata.csv").set_index("cell_id")
    umap = pd.read_csv(input_dir / "Step17_CellOracle_UMAP.csv").set_index("cell_id")

    adata = AnnData(X=counts.T)
    adata.obs_names = cells
    adata.var_names = genes
    adata.obs = meta.loc[cells].copy()
    adata.obsm[embedding_key] = umap.loc[cells, ["UMAP_1", "UMAP_2"]].to_numpy()
    adata.uns["celloracle_input_summary"] = {
        "n_cells": int(adata.n_obs),
        "n_genes": int(adata.n_vars),
        "clusters": sorted(map(str, adata.obs["seurat_clusters"].astype(str).unique())),
    }
    return adata


def plot_input_layout(adata: AnnData, perturb_gene: str, outdir: Path) -> None:
    df = pd.DataFrame(
        adata.obsm["X_umap"],
        columns=["UMAP_1", "UMAP_2"],
        index=adata.obs_names,
    ).join(
        adata.obs[
            [
                "cluster_label",
                "trajectory_state",
                "Injury_Pseudotime",
                "Internal_Maturity_Deviation",
                "Adult_Disease_Group",
            ]
        ]
    )

    palette = {
        "Cluster_2": "#5DA5DA",
        "Cluster_17": "#F17CB0",
        "Cluster_18": "#B2912F",
    }
    fig, ax = plt.subplots(figsize=(7.2, 6.2))
    for cluster, chunk in df.groupby("cluster_label", observed=False):
        ax.scatter(
            chunk["UMAP_1"],
            chunk["UMAP_2"],
            s=10,
            alpha=0.75,
            c=palette.get(cluster, "#999999"),
            label=cluster.replace("_", " "),
            linewidths=0,
        )
    ax.set_title(f"CellOracle input manifold for {perturb_gene} virtual KO")
    ax.set_xlabel("UMAP 1")
    ax.set_ylabel("UMAP 2")
    ax.legend(frameon=False, markerscale=2)
    fig.tight_layout()
    fig.savefig(outdir / f"Step17_CellOracle_Input_UMAP_{perturb_gene}.pdf")
    plt.close(fig)


def run_celloracle(
    adata: AnnData,
    outdir: Path,
    cluster_col: str,
    embedding_key: str,
    alpha: float,
    bagging_number: int,
    n_neighbors: int,
    knn_k: int,
    n_pca_dims: int,
    perturb_gene: str,
) -> None:
    from celloracle.trajectory.oracle_core import Oracle
    from celloracle.data.load_promoter_base_GRN import load_human_promoter_base_GRN

    adata.X = adata.X.copy()
    oracle = Oracle()
    oracle.import_anndata_as_raw_count(
        adata=adata,
        cluster_column_name=cluster_col,
        embedding_name=embedding_key,
    )

    base_grn = load_human_promoter_base_GRN()
    oracle.import_TF_data(TF_info_matrix=base_grn)
    oracle.perform_PCA()
    oracle.knn_imputation(
        k=knn_k,
        n_pca_dims=n_pca_dims,
        balanced=True,
        b_sight=max(knn_k * 8, 80),
        b_maxl=max(knn_k * 4, 40),
        n_jobs=4,
    )

    links = oracle.get_links(
        cluster_name_for_GRN_unit=cluster_col,
        alpha=alpha,
        bagging_number=bagging_number,
        verbose_level=1,
        model_method="bagging_ridge",
        n_jobs=4,
    )
    links.filter_links(p=0.001, weight="coef_abs", threshold_number=3000)
    links.to_hdf5(str(outdir / f"Step17_CellOracle_Links_{perturb_gene}.celloracle.links"))

    oracle.get_cluster_specific_TFdict_from_Links(links)
    oracle.fit_GRN_for_simulation(
        GRN_unit="cluster",
        alpha=alpha,
        use_cluster_specific_TFdict=True,
        verbose_level=1,
    )
    oracle.simulate_shift(perturb_condition={perturb_gene: 0}, GRN_unit="cluster")
    oracle.estimate_transition_prob(
        n_neighbors=n_neighbors,
        knn_random=True,
        sampled_fraction=1.0,
        n_jobs=4,
    )
    oracle.calculate_embedding_shift(sigma_corr=0.05)

    fig, ax = plt.subplots(figsize=(7.2, 6.2))
    oracle.plot_quiver(ax=ax, scale=20, color=None, show_background=True)
    ax.set_title(f"{perturb_gene} virtual KO vector field")
    fig.tight_layout()
    fig.savefig(outdir / f"Figure_VKO_{perturb_gene}_Quiver.pdf")
    plt.close(fig)

    delta = pd.DataFrame(
        oracle.delta_embedding,
        index=adata.obs_names,
        columns=["delta_umap_1", "delta_umap_2"],
    )
    delta = delta.join(
        adata.obs[
            [
                "cluster_label",
                "trajectory_state",
                "Adult_Disease_Group",
                "Injury_Pseudotime",
                "Internal_Maturity_Deviation",
            ]
        ]
    )
    delta["shift_magnitude"] = np.sqrt(delta["delta_umap_1"] ** 2 + delta["delta_umap_2"] ** 2)
    delta.to_csv(outdir / f"Step17_CellOracle_{perturb_gene}_KO_CellwiseShift.csv", index=True)

    by_cluster = (
        delta.groupby("cluster_label", observed=False)["shift_magnitude"]
        .agg(["mean", "median", "max", "count"])
        .reset_index()
        .rename(columns={"count": "n_cells"})
    )
    by_cluster.to_csv(outdir / f"Step17_CellOracle_{perturb_gene}_KO_ShiftSummary.csv", index=False)

    by_state = (
        delta.groupby("trajectory_state", observed=False)["shift_magnitude"]
        .agg(["mean", "median", "max", "count"])
        .reset_index()
        .rename(columns={"count": "n_cells"})
    )
    by_state.to_csv(outdir / f"Step17_CellOracle_{perturb_gene}_KO_StateSummary.csv", index=False)

    payload = {
        "status": "success",
        "perturb_gene": perturb_gene,
        "outputs": [
            f"Step17_CellOracle_Links_{perturb_gene}.celloracle.links",
            f"Figure_VKO_{perturb_gene}_Quiver.pdf",
            f"Step17_CellOracle_{perturb_gene}_KO_CellwiseShift.csv",
            f"Step17_CellOracle_{perturb_gene}_KO_ShiftSummary.csv",
            f"Step17_CellOracle_{perturb_gene}_KO_StateSummary.csv",
        ],
    }
    (outdir / f"Step17_CellOracle_Status_{perturb_gene}.json").write_text(
        json.dumps(payload, indent=2)
    )


def main() -> None:
    args = parse_args()
    input_dir = Path(args.input_dir)
    outdir = Path(args.outdir)
    outdir.mkdir(parents=True, exist_ok=True)

    adata = load_adata(input_dir, args.embedding_key)
    adata.write_h5ad(outdir / f"Step17_CellOracle_Input_{args.perturb_gene}.h5ad")
    plot_input_layout(adata, args.perturb_gene, outdir)

    run_celloracle(
        adata=adata,
        outdir=outdir,
        cluster_col=args.cluster_col,
        embedding_key=args.embedding_key,
        alpha=args.alpha,
        bagging_number=args.bagging_number,
        n_neighbors=args.n_neighbors,
        knn_k=args.knn_k,
        n_pca_dims=args.n_pca_dims,
        perturb_gene=args.perturb_gene,
    )


if __name__ == "__main__":
    main()
