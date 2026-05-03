#!/usr/bin/env python3
"""
antiSMASH BGC Batch Analysis - Complete Pipeline
Parses all .region*.gbk files from antiSMASH output, generates summaries,
statistics, high-value candidates, and publication-ready visualizations.
"""

import re
import sys
import json
from pathlib import Path
from typing import Dict, List, Tuple, Optional

import pandas as pd
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
import seaborn as sns
from Bio import SeqIO


# ==============================================================================
# Category Mapping
# ==============================================================================
CATEGORY_MAP = {
    "nrps": "NRPS", "nrps-like": "NRPS",
    "terpene": "Terpene", "terpene-precursor": "Terpene",
    "pks": "PKS", "t1pks": "PKS", "t2pks": "PKS", "t3pks": "PKS",
    "transatpks": "PKS", "pks-like": "PKS",
    "ripp": "RiPP", "ripp-like": "RiPP",
    "lanthipeptide": "RiPP",
    "lanthipeptide-class-i": "RiPP", "lanthipeptide-class-ii": "RiPP",
    "lanthipeptide-class-iii": "RiPP", "lanthipeptide-class-iv": "RiPP",
    "lanthipeptide-class-v": "RiPP",
    "thiopeptide": "RiPP", "lasso": "RiPP", "bacteriocin": "RiPP",
    "ras-ripp": "RiPP", "rre-containing": "RiPP",
    "azide-containing-RiPP": "RiPP", "azole-containing-ripp": "RiPP",
    "siderophore": "Siderophore", "ni-siderophore": "Siderophore",
    "glycopeptide": "Peptide", "lipopeptide": "Peptide",
    "ectoine": "Peptide", "opine-like-metallophore": "Peptide",
    "indole": "Indole", "tryptophan": "Indole",
    "arylpolyene": "Other", "hserlactone": "Other",
    "cyclic-lactone-autoinducer": "Other",
}

CATEGORY_PALETTE = {
    "PKS": "#e41a1c",
    "NRPS": "#377eb8",
    "PKS-NRPS Hybrid": "#984ea3",
    "Terpene": "#4daf4a",
    "RiPP": "#ff7f00",
    "Siderophore": "#a6cee3",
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


# ==============================================================================
# Parsing Functions
# ==============================================================================
def infer_category(product: str, category_qualifier: str = "") -> str:
    if category_qualifier:
        key = category_qualifier.lower()
        if key in CATEGORY_MAP:
            return CATEGORY_MAP[key]
        return category_qualifier.capitalize()
    p = product.lower()
    if key := CATEGORY_MAP.get(p):
        return key
    if "pks" in p and "nrps" in p:
        return "PKS-NRPS Hybrid"
    if "pks" in p or "pk" in p:
        return "PKS"
    if "nrps" in p:
        return "NRPS"
    if "terpene" in p or "terp" in p:
        return "Terpene"
    if "ripp" in p or "lasso" in p or "bacteriocin" in p or "lanthipeptide" in p or "thiopeptide" in p:
        return "RiPP"
    if "siderophore" in p:
        return "Siderophore"
    if "glycopeptide" in p or "lipopeptide" in p or "cyclodepsipeptide" in p:
        return "Peptide"
    if "indole" in p or "tryptophan" in p:
        return "Indole"
    if "resistance" in p or "resis" in p:
        return "Resistance"
    if "hybrid" in p:
        return "Hybrid"
    return "Other"


def get_qualifier(feature, key: str, default: str = "") -> str:
    vals = feature.qualifiers.get(key, [default])
    if isinstance(vals, list):
        return str(vals[0]) if vals else default
    return str(vals)


def get_qualifier_all(feature, key: str) -> List[str]:
    vals = feature.qualifiers.get(key, [])
    if isinstance(vals, list):
        return [str(v) for v in vals]
    return [str(vals)]


def extract_location_parts(location) -> Tuple[int, int, int]:
    try:
        start = int(location.start)
        end = int(location.end)
    except (TypeError, ValueError):
        start, end = 0, 0
    return start, end, end - start


def discover_region_gbk_files(input_dir: str) -> List[Tuple[str, str]]:
    input_path = Path(input_dir)
    results = []
    for gbk_file in sorted(input_path.rglob("*.gbk")):
        if not re.search(r"\.region\d+\.gbk$", gbk_file.name):
            continue
        sample_name = gbk_file.parent.name
        results.append((str(gbk_file), sample_name))
    return results


def parse_gbk_file(gbk_path: str, sample_name: str) -> List[Dict]:
    gbk_file = Path(gbk_path).name
    try:
        records = list(SeqIO.parse(gbk_path, "genbank"))
    except Exception as e:
        print(f"  [WARN] Failed to read {gbk_path}: {e}", file=sys.stderr)
        return []
    if not records:
        print(f"  [WARN] No records in {gbk_path}", file=sys.stderr)
        return []

    record = records[0]
    record_id = record.id or "unknown"

    region_feature = None
    protocluster_feature = None

    for feature in record.features:
        ftype = feature.type
        if ftype == "region" and region_feature is None:
            region_feature = feature
        elif ftype == "protocluster" and protocluster_feature is None:
            protocluster_feature = feature

    primary = region_feature or protocluster_feature
    if primary is None:
        print(f"  [INFO] No BGC feature found in {gbk_path}", file=sys.stderr)
        return []

    products = get_qualifier_all(primary, "product")
    bgc_type = products[0] if products else ""

    category_qualifier = get_qualifier(protocluster_feature, "category", "") if protocluster_feature else ""
    category = infer_category(bgc_type, category_qualifier)

    contig_edge_raw = get_qualifier(primary, "contig_edge", "False")
    contig_edge = contig_edge_raw in ("True", "true")

    loc_feature = region_feature or primary
    start, end, length = extract_location_parts(loc_feature.location)

    core_location = get_qualifier(protocluster_feature, "core_location", "") if protocluster_feature else ""
    region_number = get_qualifier(region_feature, "region_number", "") if region_feature else ""
    cand_numbers = get_qualifier_all(region_feature, "candidate_cluster_numbers") if region_feature else []
    proto_number = get_qualifier(protocluster_feature, "protocluster_number", "") if protocluster_feature else ""
    astool = get_qualifier(primary, "aStool", "") or get_qualifier(primary, "tool", "")
    detection_rule = get_qualifier(protocluster_feature, "detection_rule", "") if protocluster_feature else ""

    scaffold_name = record_id.split(".")[0] if record_id else "unknown"

    orig_start, orig_end = "", ""
    if record.annotations.get("comment"):
        comment = record.annotations["comment"]
        m = re.search(r"Orig\. start\s+::\s+(\d+)", comment)
        if m:
            orig_start = m.group(1)
        m = re.search(r"Orig\. end\s+::\s+(\d+)", comment)
        if m:
            orig_end = m.group(1)

    return [{
        "sample": sample_name,
        "gbk_file": gbk_file,
        "gbk_path": str(gbk_path),
        "record_id": record_id,
        "scaffold": scaffold_name,
        "bgc_type": bgc_type,
        "product_all": "; ".join(products),
        "category": category,
        "start": start,
        "end": end,
        "length": length,
        "orig_start": orig_start,
        "orig_end": orig_end,
        "contig_edge": contig_edge,
        "region_number": region_number,
        "cand_cluster_numbers": "; ".join(cand_numbers),
        "protocluster_number": proto_number,
        "core_location": core_location,
        "aStool": astool,
        "detection_rule": detection_rule,
    }]


def parse_all(input_dir: str) -> pd.DataFrame:
    gbk_files = discover_region_gbk_files(input_dir)
    if not gbk_files:
        print(f"[ERROR] No .region*.gbk files found under: {input_dir}", file=sys.stderr)
        print("  Note: antiSMASH region files end with .regionNNN.gbk", file=sys.stderr)
        sys.exit(1)

    all_records = []
    for gbk_path, sample_name in gbk_files:
        records = parse_gbk_file(gbk_path, sample_name)
        if records:
            all_records.extend(records)

    if not all_records:
        print("[ERROR] No BGC features extracted from any .region*.gbk file.", file=sys.stderr)
        sys.exit(1)

    return pd.DataFrame(all_records)


# ==============================================================================
# Scoring
# ==============================================================================
def compute_scores(df: pd.DataFrame) -> pd.DataFrame:
    total = len(df)
    max_len = df["length"].max() if df["length"].max() > 0 else 1

    type_counts = df["bgc_type"].value_counts()
    df = df.copy()
    df["type_rarity"] = df["bgc_type"].map(
        lambda t: (1 - type_counts.get(t, 1) / total)
    )
    df["length_norm"] = df["length"] / max_len
    df["is_complete"] = (~df["contig_edge"]).astype(int)
    df["bonus_industrial"] = df["bgc_type"].str.lower().apply(
        lambda t: 1 if "pks" in t or "nrps" in t else 0
    )
    df["bonus_hybrid"] = df["bgc_type"].str.lower().str.contains("hybrid").astype(int)
    df["score"] = (
        df["is_complete"] * 3
        + df["length_norm"] * 4
        + df["type_rarity"] * 3
        + df["bonus_industrial"]
        + df["bonus_hybrid"]
    )
    return df.sort_values("score", ascending=False)


# ==============================================================================
# Statistics
# ==============================================================================
def global_stats(df: pd.DataFrame) -> str:
    lines = []
    lines.append(f"Total BGCs: {len(df)}")
    lines.append(f"Unique samples: {df['sample'].nunique()}")
    lines.append(f"GBK files scanned: {df['gbk_file'].nunique()}")
    lines.append(f"Unique BGC types: {df['bgc_type'].nunique()}")
    lines.append(f"Unique scaffolds: {df['scaffold'].nunique()}")
    lines.append("")
    lines.append("--- BGC Type Distribution ---")
    for bgc_type, cnt in df["bgc_type"].value_counts().items():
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
    lines.append("--- Length Statistics (bp) ---")
    lines.append(f"  Mean BGC length: {df['length'].mean():.0f} bp")
    lines.append(f"  Median BGC length: {df['length'].median():.0f} bp")
    lines.append(f"  Max BGC length: {df['length'].max():.0f} bp")
    lines.append(f"  Min BGC length: {df['length'].min():.0f} bp")
    lines.append(f"  Std BGC length: {df['length'].std():.0f} bp")
    lines.append("")
    lines.append("--- Sample-Level Summary ---")
    sample_summary = df.groupby("sample").agg(
        total_bgc=("bgc_type", "count"),
        n_complete=("contig_edge", lambda x: (~x).sum()),
        n_partial=("contig_edge", "sum"),
        unique_types=("bgc_type", "nunique"),
        mean_length=("length", "mean"),
        max_length=("length", "max"),
    ).sort_values("total_bgc", ascending=False)
    for _, row in sample_summary.iterrows():
        lines.append(f"  {row.name}: {int(row['total_bgc'])} BGCs "
                     f"({int(row['n_complete'])} complete, {int(row['n_partial'])} partial), "
                     f"{int(row['unique_types'])} types, "
                     f"mean_len={row['mean_length']:.0f}bp, max_len={row['max_length']:.0f}bp")
    return "\n".join(lines)


# ==============================================================================
# Visualizations
# ==============================================================================
def plot_bgc_type_distribution(df: pd.DataFrame, output_dir: Path):
    type_order = df["bgc_type"].value_counts().index.tolist()

    fig, ax = plt.subplots(figsize=(max(8, len(type_order) * 0.7 + 2), 6), dpi=150)
    counts = df["bgc_type"].value_counts().reindex(type_order)
    cats = df.groupby("bgc_type")["category"].first().reindex(type_order)

    colors = [CATEGORY_PALETTE.get(c, "#cccccc") for c in cats]

    bars = ax.bar(range(len(type_order)), counts.values, color=colors, edgecolor="white", linewidth=0.5)

    for bar, cnt in zip(bars, counts.values):
        ax.text(bar.get_x() + bar.get_width() / 2, bar.get_height() + 0.05,
                str(cnt), ha="center", va="bottom", fontsize=9)

    ax.set_xticks(range(len(type_order)))
    ax.set_xticklabels(type_order, rotation=45, ha="right", fontsize=9)
    ax.set_xlabel("BGC Type", fontsize=11)
    ax.set_ylabel("Count", fontsize=11)
    ax.set_title("Distribution of BGC Types Across All Samples", fontsize=13, fontweight="bold")

    unique_cats = list(dict.fromkeys(cats))
    legend_patches = [mpatches.Patch(fc=CATEGORY_PALETTE.get(c, "#cccccc"), label=c)
                     for c in unique_cats]
    ax.legend(handles=legend_patches, title="Category", loc="upper right", fontsize=8)

    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.set_ylim(0, counts.max() * 1.15)
    plt.tight_layout()

    out_png = output_dir / "bgc_type_distribution.png"
    fig.savefig(out_png, dpi=150, bbox_inches="tight")
    plt.close(fig)
    print(f"[OK] Saved: {out_png}")
    return out_png


def plot_heatmap(df: pd.DataFrame, output_dir: Path):
    pivot = df.pivot_table(index="sample", columns="bgc_type", values="length",
                           aggfunc="count", fill_value=0)

    fig, ax = plt.subplots(
        figsize=(max(10, pivot.shape[1] * 0.8 + 2), max(5, pivot.shape[0] * 0.5 + 2)), dpi=150)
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
    fig.savefig(out_png, dpi=150, bbox_inches="tight")
    plt.close(fig)
    print(f"[OK] Saved: {out_png}")
    return out_png


def plot_category_pie(df: pd.DataFrame, output_dir: Path):
    cat_counts = df["category"].value_counts()
    ordered = [c for c in CATEGORY_ORDER if c in cat_counts.index]
    remaining = [c for c in cat_counts.index if c not in ordered]
    ordered += remaining

    colors = [CATEGORY_PALETTE.get(c, "#cccccc") for c in ordered]
    values = [cat_counts.get(c, 0) for c in ordered]
    labels = [f"{c} ({v})" for c, v in zip(ordered, values)]

    fig, ax = plt.subplots(figsize=(8, 8), dpi=150)
    wedges, texts = ax.pie(values, colors=colors, startangle=90,
                            wedgeprops=dict(width=0.5, edgecolor="white"),
                            textprops={'fontsize': 9})
    ax.legend(wedges, labels, title="Category", loc="center left",
              bbox_to_anchor=(1, 0, 0.5, 1), fontsize=9)
    ax.set_title("BGC Category Distribution (Donut Chart)", fontsize=13, fontweight="bold")
    plt.tight_layout()

    out_png = output_dir / "bgc_category_pie.png"
    fig.savefig(out_png, dpi=150, bbox_inches="tight")
    plt.close(fig)
    print(f"[OK] Saved: {out_png}")
    return out_png


# ==============================================================================
# Main Pipeline
# ==============================================================================
def main():
    input_dir = "/mnt/cephfs/s2z2/SProject/02-meta/13-metabolism/claude/data/3-antismash"
    output_dir = Path("/home/com4/.claude/skills/antismash-bgc/workspace/iteration-1/eval-0_with_skill/outputs")

    output_dir.mkdir(parents=True, exist_ok=True)

    print(f"\n{'='*70}")
    print(" antiSMASH BGC Batch Analysis Pipeline")
    print(f"{'='*70}")
    print(f"Input directory: {input_dir}")
    print(f"Output directory: {output_dir}")

    # Step 1: Parse all .region*.gbk files
    print(f"\n[Step 1] Discovering and parsing .region*.gbk files...")
    df = parse_all(input_dir)
    print(f"  -> Parsed {len(df)} BGCs from {df['sample'].nunique()} samples")

    # Step 2: Save full summary
    print(f"\n[Step 2] Saving full BGC summary...")
    summary_csv = output_dir / "bgc_summary.csv"
    df.to_csv(summary_csv, index=False)
    print(f"  -> Saved: {summary_csv}")

    # Step 3: Compute scores
    print(f"\n[Step 3] Computing high-value BGC scores...")
    df_scored = compute_scores(df)
    print(f"  -> Score range: {df_scored['score'].min():.2f} - {df_scored['score'].max():.2f}")

    # Step 4: Global statistics
    print(f"\n[Step 4] Computing global statistics...")
    stats = global_stats(df_scored)
    stats_file = output_dir / "bgc_statistics.txt"
    stats_file.write_text(stats)
    print(f"  -> Saved: {stats_file}")
    print(f"\n{'='*70}")
    print("GLOBAL STATISTICS")
    print(f"{'='*70}")
    print(stats)

    # Step 5: Pivot table
    print(f"\n[Step 5] Building sample x BGC type matrix...")
    pivot = df_scored.pivot_table(index="sample", columns="bgc_type",
                                   values="length", aggfunc="count", fill_value=0)
    matrix_csv = output_dir / "sample_bgctype_matrix.csv"
    pivot.to_csv(matrix_csv)
    print(f"  -> Saved: {matrix_csv}")
    print(f"  -> Matrix shape: {pivot.shape[0]} samples x {pivot.shape[1]} BGC types")

    # Step 6: Top candidates
    print(f"\n[Step 6] Identifying top 15 high-value BGC candidates...")
    top_n = 15
    top = df_scored.head(top_n)
    display_cols = ["sample", "gbk_file", "bgc_type", "category", "start", "end",
                    "length", "contig_edge", "score"]
    top_csv = output_dir / "top_bgc_candidates.csv"
    top[display_cols].to_csv(top_csv, index=False)
    print(f"  -> Saved: {top_csv}")
    print(f"\n{'='*70}")
    print(f"TOP {top_n} HIGH-VALUE BGC CANDIDATES")
    print(f"{'='*70}")
    print(top[display_cols].to_string(index=False))

    # Step 7: Visualizations
    print(f"\n[Step 7] Generating visualizations...")
    plot_bgc_type_distribution(df_scored, output_dir)
    plot_heatmap(df_scored, output_dir)
    plot_category_pie(df_scored, output_dir)

    # Step 8: Final report
    print(f"\n{'='*70}")
    print("PIPELINE COMPLETE")
    print(f"{'='*70}")
    print(f"Input:    {input_dir}")
    print(f"Output:   {output_dir}")
    print(f"BGCs:     {len(df)}")
    print(f"Samples:  {df['sample'].nunique()}")
    print(f"Types:    {df['bgc_type'].nunique()}")
    print(f"\nOutput files:")
    for f in sorted(output_dir.iterdir()):
        print(f"  {f.name}")
    print(f"{'='*70}\n")


if __name__ == "__main__":
    main()