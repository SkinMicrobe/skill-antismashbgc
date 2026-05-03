#!/usr/bin/env python3
"""
Analysis and visualization script for antiSMASH BGC data.
Produces statistics, high-value BGC recommendations, and publication-ready plots.
"""

import argparse
import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import seaborn as sns

# Category color palette
CATEGORY_PALETTE = {
    "PKS": "#e41a1c",
    "NRPS": "#377eb8",
    "PKS-NRPS Hybrid": "#984ea3",
    "Terpene": "#4daf4a",
    "RiPP": "#ff7f00",
    "Siderophore": "#ffff33",
    "Peptide": "#a65628",
    "Indole": "#f781bf",
    "Hybrid": "#999999",
    "Resistance": "#66c2a5",
    "Other": "#cccccc",
}

CATEGORY_ORDER = [
    "PKS", "NRPS", "PKS-NRPS Hybrid", "Terpene", "RiPP",
    "Siderophore", "Peptide", "Indole", "Hybrid", "Resistance", "Other"
]


def compute_scores(df: pd.DataFrame) -> pd.DataFrame:
    """Compute high-value BGC scores."""
    total = len(df)
    max_len = df["length"].max() if df["length"].max() > 0 else 1

    # Rarity: inverse frequency of each bgc_type
    type_counts = df["bgc_type"].value_counts()
    df = df.copy()
    df["type_rarity"] = df["bgc_type"].map(
        lambda t: (1 - type_counts.get(t, 1) / total)
    )

    # Length normalized (0-1 scaled)
    df["length_norm"] = df["length"] / max_len

    # Completeness: not at contig edge
    df["is_complete"] = (~df["contig_edge"]).astype(int)

    # Bonus flags
    df["bonus_industrial"] = df["bgc_type"].str.lower().apply(
        lambda t: 1 if "pks" in t or "nrps" in t else 0
    )
    df["bonus_hybrid"] = df["bgc_type"].str.lower().str.contains("hybrid").astype(int)

    # Composite score
    df["score"] = (
        df["is_complete"] * 3
        + df["length_norm"] * 4
        + df["type_rarity"] * 3
        + df["bonus_industrial"]
        + df["bonus_hybrid"]
    )

    return df.sort_values("score", ascending=False)


def global_stats(df: pd.DataFrame) -> str:
    lines = []
    lines.append(f"Total BGCs: {len(df)}")
    lines.append(f"Unique samples: {df['sample'].nunique()}")
    lines.append(f"GBK files scanned: {df['gbk_file'].nunique()}")
    lines.append(f"Unique BGC types: {df['bgc_type'].nunique()}")
    lines.append("")
    lines.append("--- BGC Type Distribution ---")
    for bgc_type, cnt in df["bgc_type"].value_counts().head(10).items():
        pct = cnt / len(df) * 100
        lines.append(f"  {bgc_type}: {cnt} ({pct:.1f}%)")
    lines.append("")
    lines.append("--- Category Distribution ---")
    for cat, cnt in df["category"].value_counts().items():
        pct = cnt / len(df) * 100
        lines.append(f"  {cat}: {cnt} ({pct:.1f}%)")
    lines.append("")
    lines.append("--- Contig Edge Summary ---")
    n_complete = (~df["contig_edge"]).sum()
    n_partial = df["contig_edge"].sum()
    lines.append(f"  Complete (not on edge): {n_complete} ({n_complete/len(df)*100:.1f}%)")
    lines.append(f"  Partial (on edge): {n_partial} ({n_partial/len(df)*100:.1f}%)")
    lines.append("")
    lines.append("--- Length Statistics ---")
    lines.append(f"  Mean BGC length: {df['length'].mean():.0f} bp")
    lines.append(f"  Median BGC length: {df['length'].median():.0f} bp")
    lines.append(f"  Max BGC length: {df['length'].max():.0f} bp")
    lines.append(f"  Min BGC length: {df['length'].min():.0f} bp")
    return "\n".join(lines)


def sample_stats(df: pd.DataFrame) -> pd.DataFrame:
    """Sample-level summary table."""
    return (df.groupby("sample")
            .agg(
                total_bgc=("bgc_type", "count"),
                n_complete=("contig_edge", lambda x: (~x).sum()),
                n_partial=("contig_edge", "sum"),
                unique_types=("bgc_type", "nunique"),
                mean_length=("length", "mean"),
            )
            .reset_index()
            .sort_values("total_bgc", ascending=False))


def plot_bgc_type_distribution(df: pd.DataFrame, output_dir: Path):
    """Bar chart of BGC type distribution."""
    type_order = df["bgc_type"].value_counts().index.tolist()

    fig, ax = plt.subplots(figsize=(max(8, len(type_order) * 0.6 + 2), 6), dpi=150)
    counts = df["bgc_type"].value_counts().reindex(type_order)
    cats = df.groupby("bgc_type")["category"].first().reindex(type_order)

    colors = [CATEGORY_PALETTE.get(c, "#cccccc") for c in cats]

    bars = ax.bar(range(len(type_order)), counts.values, color=colors, edgecolor="white", linewidth=0.5)

    for bar, cnt in zip(bars, counts.values):
        ax.text(bar.get_x() + bar.get_width() / 2, bar.get_height() + 0.1,
                str(cnt), ha="center", va="bottom", fontsize=9)

    ax.set_xticks(range(len(type_order)))
    ax.set_xticklabels(type_order, rotation=45, ha="right", fontsize=9)
    ax.set_xlabel("BGC Type", fontsize=11)
    ax.set_ylabel("Count", fontsize=11)
    ax.set_title("Distribution of BGC Types Across All Samples", fontsize=13, fontweight="bold")

    unique_cats = cats.unique()
    legend_patches = [plt.Rectangle((0, 0), 1, 1, fc=CATEGORY_PALETTE.get(c, "#cccccc"))
                     for c in unique_cats]
    ax.legend(legend_patches, unique_cats, title="Category", loc="upper right", fontsize=8)

    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    plt.tight_layout()

    out_png = output_dir / "bgc_type_distribution.png"
    out_pdf = output_dir / "bgc_type_distribution.pdf"
    fig.savefig(out_png, dpi=150, bbox_inches="tight")
    fig.savefig(out_pdf, bbox_inches="tight")
    plt.close(fig)
    print(f"[OK] Saved {out_png} and {out_pdf}")


def plot_heatmap(df: pd.DataFrame, output_dir: Path):
    """Sample x BGC type heatmap."""
    pivot = df.pivot_table(index="sample", columns="bgc_type", values="length",
                           aggfunc="count", fill_value=0)

    fig, ax = plt.subplots(
        figsize=(max(10, pivot.shape[1] * 0.8 + 2), max(5, pivot.shape[0] * 0.4 + 2)), dpi=150)
    sns.heatmap(pivot, annot=True, fmt="d", cmap="YlOrRd", ax=ax,
                linewidths=0.5, linecolor="white",
                cbar_kws={"label": "BGC Count"})
    ax.set_title("BGC Type Distribution per Sample", fontsize=13, fontweight="bold")
    ax.set_xlabel("BGC Type", fontsize=11)
    ax.set_ylabel("Sample", fontsize=11)
    plt.xticks(rotation=45, ha="right", fontsize=9)
    plt.yticks(fontsize=9)
    plt.tight_layout()

    out_png = output_dir / "bgc_heatmap.png"
    out_pdf = output_dir / "bgc_heatmap.pdf"
    fig.savefig(out_png, dpi=150, bbox_inches="tight")
    fig.savefig(out_pdf, bbox_inches="tight")
    plt.close(fig)
    print(f"[OK] Saved {out_png} and {out_pdf}")


def plot_category_pie(df: pd.DataFrame, output_dir: Path):
    """Category donut chart."""
    cat_counts = df["category"].value_counts()
    ordered = [c for c in CATEGORY_ORDER if c in cat_counts.index]
    remaining = [c for c in cat_counts.index if c not in ordered]
    ordered += remaining

    colors = [CATEGORY_PALETTE.get(c, "#cccccc") for c in ordered]
    values = [cat_counts.get(c, 0) for c in ordered]
    labels = [f"{c} ({v})" for c, v in zip(ordered, values)]

    fig, ax = plt.subplots(figsize=(8, 8), dpi=150)
    wedges, texts = ax.pie(values, colors=colors, startangle=90,
                            wedgeprops=dict(width=0.5, edgecolor="white"))
    ax.legend(wedges, labels, title="Category", loc="center left",
              bbox_to_anchor=(1, 0, 0.5, 1), fontsize=9)
    ax.set_title("BGC Category Distribution", fontsize=13, fontweight="bold")
    plt.tight_layout()

    out_png = output_dir / "bgc_category_pie.png"
    fig.savefig(out_png, dpi=150, bbox_inches="tight")
    plt.close(fig)
    print(f"[OK] Saved {out_png}")


def main():
    parser = argparse.ArgumentParser(description="Analyze and visualize antiSMASH BGC data")
    parser.add_argument("summary_csv", help="Output from parse_antismash.py (bgc_summary.csv)")
    parser.add_argument("-o", "--output-dir", default="antismash_bgc_results",
                        help="Output directory for results")
    parser.add_argument("--top-n", type=int, default=15, help="Number of top candidates to report")
    args = parser.parse_args()

    output_dir = Path(args.output_dir)
    output_dir.mkdir(parents=True, exist_ok=True)

    df = pd.read_csv(args.summary_csv)

    df_scored = compute_scores(df)

    stats = global_stats(df_scored)
    stats_file = output_dir / "bgc_statistics.txt"
    stats_file.write_text(stats)
    print(f"[OK] Statistics saved to {stats_file}")

    sample_summary = sample_stats(df_scored)
    sample_summary.to_csv(output_dir / "sample_summary.csv", index=False)

    pivot = df_scored.pivot_table(index="sample", columns="bgc_type",
                                   values="length", aggfunc="count", fill_value=0)
    pivot.to_csv(output_dir / "sample_bgctype_matrix.csv")

    top = df_scored.head(args.top_n)
    display_cols = ["sample", "gbk_file", "bgc_type", "category", "start", "end",
                    "length", "contig_edge", "score"]
    top[display_cols].to_csv(output_dir / "top_bgc_candidates.csv", index=False)

    print(f"\n{'='*60}")
    print("GLOBAL STATISTICS")
    print(f"{'='*60}")
    print(stats)

    print(f"\n{'='*60}")
    print(f"TOP {args.top_n} HIGH-VALUE BGC CANDIDATES")
    print(f"{'='*60}")
    print(top[display_cols].to_string(index=False))

    plot_bgc_type_distribution(df_scored, output_dir)
    plot_heatmap(df_scored, output_dir)
    plot_category_pie(df_scored, output_dir)

    print(f"\n[OK] All results saved to: {output_dir}")


if __name__ == "__main__":
    main()
