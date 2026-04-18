#!/usr/bin/env python3
from __future__ import annotations

import argparse
from pathlib import Path

import matplotlib.pyplot as plt
import pandas as pd
import seaborn as sns


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description="Plot CellOracle shift magnitude summaries.")
    parser.add_argument("--indir", required=True)
    parser.add_argument("--gene", required=True)
    return parser.parse_args()


def main() -> None:
    args = parse_args()
    indir = Path(args.indir)
    gene = args.gene

    cellwise = indir / f"Step17_CellOracle_{gene}_KO_CellwiseShift.csv"
    summary = indir / f"Step17_CellOracle_{gene}_KO_ShiftSummary.csv"
    state_summary = indir / f"Step17_CellOracle_{gene}_KO_StateSummary.csv"
    out_pdf = indir / f"Figure_VKO_{gene}_ShiftMagnitude.pdf"
    out_png = indir / f"Figure_VKO_{gene}_ShiftMagnitude.png"

    df = pd.read_csv(cellwise)
    sum_df = pd.read_csv(summary)
    state_df = pd.read_csv(state_summary)

    sns.set_theme(style="whitegrid", context="talk")

    cluster_order = ["Cluster_2", "Cluster_17", "Cluster_18"]
    cluster_palette = {
        "Cluster_2": "#5DA5DA",
        "Cluster_17": "#F17CB0",
        "Cluster_18": "#B2912F",
    }
    state_order = ["early_stable", "transitional_stress", "late_exhaustion"]
    state_palette = {
        "early_stable": "#6BAED6",
        "transitional_stress": "#FDAE6B",
        "late_exhaustion": "#E6550D",
    }

    fig, axes = plt.subplots(1, 2, figsize=(13.5, 5.4), gridspec_kw={"width_ratios": [1.3, 1.0]})

    sns.violinplot(
        data=df,
        x="cluster_label",
        y="shift_magnitude",
        order=cluster_order,
        palette=cluster_palette,
        inner=None,
        cut=0,
        linewidth=0.9,
        ax=axes[0],
    )
    sns.boxplot(
        data=df,
        x="cluster_label",
        y="shift_magnitude",
        order=cluster_order,
        width=0.22,
        showcaps=True,
        boxprops={"facecolor": "white", "zorder": 3},
        whiskerprops={"linewidth": 1.1},
        medianprops={"color": "#222222", "linewidth": 1.4},
        showfliers=False,
        ax=axes[0],
    )
    axes[0].set_title(f"{gene} virtual KO: cluster-wise shift")
    axes[0].set_xlabel("")
    axes[0].set_ylabel("Shift magnitude")
    axes[0].set_xticklabels(["Cluster 2", "Cluster 17", "Cluster 18"])

    sns.barplot(
        data=state_df,
        x="trajectory_state",
        y="mean",
        order=state_order,
        palette=state_palette,
        edgecolor="black",
        linewidth=0.8,
        ax=axes[1],
    )
    axes[1].set_title(f"{gene} virtual KO: trajectory-state mean shift")
    axes[1].set_xlabel("")
    axes[1].set_ylabel("Mean shift")
    axes[1].set_xticklabels(["Early", "Intermediate", "Late"], rotation=20)
    for i, row in enumerate(state_df.itertuples(index=False)):
        axes[1].text(i, row.mean + 0.015, f"{row.mean:.3f}", ha="center", va="bottom", fontsize=11)

    for ax in axes:
        ax.spines["top"].set_visible(False)
        ax.spines["right"].set_visible(False)

    fig.tight_layout()
    fig.savefig(out_pdf, bbox_inches="tight")
    fig.savefig(out_png, dpi=300, bbox_inches="tight")
    plt.close(fig)
    print(f"Saved: {out_pdf}")
    print(f"Saved: {out_png}")


if __name__ == "__main__":
    main()
