#!/usr/bin/env python3
"""
antiSMASH BGC Analysis — Extract top 20 BGC candidates from antiSMASH results.
"""

import os
import re
import sys
from pathlib import Path

try:
    from Bio import SeqIO
except ImportError:
    sys.exit("ERROR: biopython not installed. Run: pip install biopython")

import pandas as pd
import numpy as np

# ── Configuration ──────────────────────────────────────────────────────────────
INPUT_DIR = "/mnt/cephfs/s2z2/SProject/02-meta/13-metabolism/claude/data/3-antismash"
OUT_DIR   = "/home/com4/.claude/skills/antismash-bgc/workspace/iteration-1/eval-2_with_skill/outputs"
os.makedirs(OUT_DIR, exist_ok=True)

# ── Category mapping ───────────────────────────────────────────────────────────
CATEGORY_MAP = {
    "NRPS": "NRPS",
    "NRPS-like": "NRPS",
    "terpene": "Terpene",
    "terpene-precursor": "Terpene",
    "PKS": "PKS",
    "T1PKS": "PKS",
    "T3PKS": "PKS",
    "transatpks": "PKS",
    "RiPP": "RiPP",
    "RiPP-like": "RiPP",
    "lanthipeptide-class-i": "RiPP",
    "lanthipeptide-class-ii": "RiPP",
    "lanthipeptide-class-iii": "RiPP",
    "lanthipeptide-class-iv": "RiPP",
    "lanthipeptide-class-v": "RiPP",
    "lanthipeptide": "RiPP",
    "thiopeptide": "RiPP",
    "bacteriocin": "RiPP",
    "NI-siderophore": "Siderophore",
    "siderophore": "Siderophore",
    "glycopeptide": "Peptide",
    "lipopeptide": "Peptide",
    "ectoine": "Peptide",
    "indole": "Indole",
}
CAT_PALETTE = {
    "NRPS": "#E41A1C", "PKS": "#377EB8", "Terpene": "#4DAF4A",
    "RiPP": "#984EA3", "Siderophore": "#FF7F00", "Peptide": "#FFFF33",
    "Indole": "#A65628", "Other": "#999999",
}

def infer_category(bgc_type: str) -> str:
    key = bgc_type.strip().lower()
    for k, v in CATEGORY_MAP.items():
        if key == k.lower():
            return v
    return "Other"

# ── Step 1: Discover .region*.gbk files ────────────────────────────────────────
input_path = Path(INPUT_DIR)
region_files = sorted(input_path.rglob("*.region*.gbk"))
print(f"[Step 1] Found {len(region_files)} .region*.gbk files")

if not region_files:
    print("ERROR: No .region*.gbk files found!")
    sys.exit(1)

# ── Step 2: Parse each file ────────────────────────────────────────────────────
records = []
skipped = 0

for fpath in region_files:
    sample = fpath.parent.name
    fname  = fpath.name

    try:
        record = list(SeqIO.parse(str(fpath), "genbank"))[0]
    except Exception as e:
        print(f"  [WARN] Could not parse {fname}: {e}")
        skipped += 1
        continue

    # Clean scaffold name
    scaffold = record.id.split(".")[0] if record.id else fname.replace(".gbk","")

    # Find region feature
    region_feats = [f for f in record.features if f.type == "region"]
    if not region_feats:
        print(f"  [WARN] No 'region' feature in {fname}")
        skipped += 1
        continue

    region_feat = region_feats[0]

    # Extract qualifiers
    qualifiers = region_feat.qualifiers

    # Products
    product_list = qualifiers.get("product", [])
    product_all  = "; ".join(product_list) if product_list else ""
    bgc_type     = product_list[0] if product_list else "Unknown"

    # Contig edge
    contig_edge_raw = qualifiers.get("contig_edge", [""])[0]
    contig_edge = contig_edge_raw in ("True", "true")

    # Location
    try:
        loc_str = str(region_feat.location)
        m_start = re.search(r"(\d+):", loc_str)
        m_end   = re.search(r":(\d+)", loc_str)
        start_coord = int(m_start.group(1)) if m_start else None
        end_coord   = int(m_end.group(1))   if m_end   else None
        length = end_coord - start_coord if (start_coord and end_coord) else None
    except Exception:
        start_coord, end_coord, length = None, None, None

    # Region number
    region_numbers = qualifiers.get("region_number", [""])[0]
    region_number  = str(region_numbers).strip()

    # Candidate cluster numbers
    cand_numbers = qualifiers.get("candidate_cluster_numbers", [])
    cand_cluster_numbers = "; ".join(cand_numbers) if cand_numbers else ""

    # aStool
    aStool = qualifiers.get("aStool", [qualifiers.get("tool", [""])[0]])[0]

    # Detection rule
    detection_rule = ""
    protocluster_feats = [f for f in record.features if f.type == "protocluster"]
    if protocluster_feats:
        detection_rule = protocluster_feats[0].qualifiers.get("detection_rule", [""])[0]
        protocluster_number = str(protocluster_feats[0].qualifiers.get("protocluster_number", [""])[0])
        core_location = str(protocluster_feats[0].qualifiers.get("core_location", [""])[0])
    else:
        protocluster_number = ""
        core_location = ""

    # Original coordinates from COMMENT block
    orig_start, orig_end = None, None
    for comment_line in qualifiers.get("note", []):
        ms = re.search(r"Orig\. start :: (\d+)", comment_line)
        me = re.search(r"Orig\. end :: (\d+)",   comment_line)
        if ms: orig_start = int(ms.group(1))
        if me: orig_end   = int(me.group(1))

    # CDS count
    cds_count = sum(1 for f in record.features if f.type == "CDS")

    # Gene names from CDS features
    gene_names = []
    for f in record.features:
        if f.type == "CDS":
            gn = f.qualifiers.get("gene", [""])[0]
            if gn:
                gene_names.append(gn)
    genes_str = "; ".join(gene_names[:20])  # cap for display
    if len(gene_names) > 20:
        genes_str += f" ... (+{len(gene_names)-20} more)"

    records.append({
        "sample": sample,
        "gbk_file": fname,
        "gbk_path": str(fpath),
        "record_id": record.id,
        "scaffold": scaffold,
        "bgc_type": bgc_type,
        "product_all": product_all,
        "category": infer_category(bgc_type),
        "start": start_coord,
        "end": end_coord,
        "length": length,
        "contig_edge": contig_edge,
        "region_number": region_number,
        "cand_cluster_numbers": cand_cluster_numbers,
        "protocluster_number": protocluster_number,
        "core_location": core_location,
        "aStool": aStool,
        "detection_rule": detection_rule,
        "orig_start": orig_start,
        "orig_end": orig_end,
        "cds_count": cds_count,
        "genes": genes_str,
    })

print(f"[Step 2] Parsed {len(records)} BGCs ({skipped} skipped)")
df = pd.DataFrame(records)

# ── Step 3: Global Statistics ──────────────────────────────────────────────────
print("\n" + "="*70)
print("STEP 3 — Global Statistics")
print("="*70)
print(f"Total BGCs       : {len(df)}")
print(f"Unique samples   : {df['sample'].nunique()}")
print(f"Total region files scanned: {len(region_files)}")
print(f"\nBGC type distribution (top 15):")
print(df['bgc_type'].value_counts().head(15).to_string())
print(f"\nCategory distribution:")
print(df['category'].value_counts().to_string())
print(f"\nContig edge summary:")
print(df['contig_edge'].value_counts().to_string())
print(f"\nLength statistics (bp):")
print(df['length'].describe().to_string())

# ── Step 4: Sample-level statistics ──────────────────────────────────────────
print("\n" + "="*70)
print("STEP 4 — Sample-Level Statistics")
print("="*70)
sample_stats = df.groupby("sample").agg(
    total_bgc=("bgc_type", "count"),
    complete=("contig_edge", lambda x: (~x).sum()),
    partial=("contig_edge", lambda x: x.sum()),
    unique_types=("bgc_type", "nunique"),
    mean_length=("length", "mean"),
    median_length=("length", "median"),
).round(1)
sample_stats.columns = ["Total BGC", "Complete", "Partial", "Unique Types", "Mean Length", "Median Length"]
print(sample_stats.to_string())

# Pivot table: sample × BGC type
pivot = pd.crosstab(df["sample"], df["bgc_type"])
pivot_path = os.path.join(OUT_DIR, "sample_bgctype_matrix.csv")
pivot.to_csv(pivot_path)
print(f"\nPivot table saved: {pivot_path}")

# ── Step 5: Score top 20 BGC candidates ──────────────────────────────────────
print("\n" + "="*70)
print("STEP 5 — Top 20 BGC Candidates (Scoring)")
print("="*70)

# Per-type frequency for scoring
type_freq = df["bgc_type"].value_counts(normalize=True).to_dict()
max_length = df["length"].max() if df["length"].max() else 1
total = len(df)

def compute_score(row):
    score = 0.0
    # +3 if NOT at contig edge (complete BGC)
    score += (0 if row["contig_edge"] else 3)
    # +0~4 scaled by length
    if row["length"]:
        score += min(row["length"] / max_length, 1.0) * 4
    # +0~3 for rare types (lower frequency = higher bonus)
    freq = type_freq.get(row["bgc_type"], 1.0)
    score += (1 - freq) * 3
    # +1 industrial bonus for PKS/NRPS
    if "pks" in row["bgc_type"].lower() or "nrps" in row["bgc_type"].lower():
        score += 1
    # +1 hybrid bonus
    if "hybrid" in row["bgc_type"].lower():
        score += 1
    return round(score, 3)

df["score"] = df.apply(compute_score, axis=1)

# Sort by score descending
top20 = df.sort_values("score", ascending=False).head(20).copy()

# Print top 20 table
display_cols = ["sample","bgc_type","product_all","category","length","contig_edge","cds_count","score"]
print(top20[display_cols].to_string(index=False))

# ── Step 6: Visualizations ─────────────────────────────────────────────────────
try:
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    import matplotlib.patches as mpatches
    import seaborn as sns

    # ── Figure 1: BGC Type Bar Chart ──────────────────────────────────────────
    fig1, ax1 = plt.subplots(figsize=(14, 6))
    type_counts = df["bgc_type"].value_counts()
    cat_for_color = df.drop_duplicates("bgc_type").set_index("bgc_type")["category"]
    colors = [CAT_PALETTE.get(cat_for_color.get(t, "Other"), "#999999") for t in type_counts.index]

    bars = ax1.bar(range(len(type_counts)), type_counts.values, color=colors, edgecolor="white", linewidth=0.5)
    ax1.set_xticks(range(len(type_counts)))
    ax1.set_xticklabels(type_counts.index, rotation=45, ha="right", fontsize=9)
    ax1.set_ylabel("Count", fontsize=11)
    ax1.set_title("Distribution of BGC Types Across All Samples", fontsize=13, fontweight="bold")
    for bar, val in zip(bars, type_counts.values):
        ax1.text(bar.get_x() + bar.get_width()/2, bar.get_height() + 0.1,
                 str(val), ha="center", va="bottom", fontsize=8)

    # Legend for categories
    legend_patches = [mpatches.Patch(color=v, label=k) for k, v in CAT_PALETTE.items()
                     if k in cat_for_color.values]
    ax1.legend(handles=legend_patches, title="Category", fontsize=8, loc="upper right")
    plt.tight_layout()
    fig1.savefig(os.path.join(OUT_DIR, "bgc_type_distribution.png"), dpi=150, bbox_inches="tight")
    print(f"[Step 6] Saved bgc_type_distribution.png")

    # ── Figure 2: Sample × BGC Type Heatmap ────────────────────────────────────
    if pivot.shape[0] > 0 and pivot.shape[1] > 0:
        fig2, ax2 = plt.subplots(figsize=(max(6, pivot.shape[1]*1.5), max(4, pivot.shape[0]*0.6)))
        sns.heatmap(pivot, annot=True, fmt="d", cmap="YlOrRd", ax=ax2,
                    linewidths=0.5, linecolor="white", cbar_kws={"label": "BGC Count"})
        ax2.set_title("BGC Type Distribution per Sample", fontsize=13, fontweight="bold")
        ax2.set_xlabel("BGC Type", fontsize=11)
        ax2.set_ylabel("Sample", fontsize=11)
        plt.xticks(rotation=45, ha="right")
        plt.tight_layout()
        fig2.savefig(os.path.join(OUT_DIR, "bgc_heatmap.png"), dpi=150, bbox_inches="tight")
        print(f"[Step 6] Saved bgc_heatmap.png")

    # ── Figure 3: Category Donut Chart ─────────────────────────────────────────
    fig3, ax3 = plt.subplots(figsize=(8, 8))
    cat_counts = df["category"].value_counts()
    cat_colors = [CAT_PALETTE.get(c, "#999999") for c in cat_counts.index]
    wedges, texts, autotexts = ax3.pie(
        cat_counts.values, labels=cat_counts.index, colors=cat_colors,
        autopct="%1.1f%%", startangle=90, pctdistance=0.75,
        wedgeprops=dict(width=0.5, edgecolor="white"))
    for at in autotexts:
        at.set_fontsize(10)
    for t in texts:
        t.set_fontsize(10)
    ax3.set_title("BGC Category Distribution", fontsize=13, fontweight="bold")
    plt.tight_layout()
    fig3.savefig(os.path.join(OUT_DIR, "bgc_category_pie.png"), dpi=150, bbox_inches="tight")
    print(f"[Step 6] Saved bgc_category_pie.png")

except ImportError as e:
    print(f"[Step 6] Skipping visualizations: {e}")
except Exception as e:
    print(f"[Step 6] Visualization error: {e}")

# ── Step 7: Save output files ─────────────────────────────────────────────────
print("\n" + "="*70)
print("STEP 7 — Saving Output Files")
print("="*70)

# Full summary
summary_path = os.path.join(OUT_DIR, "bgc_summary.csv")
df.to_csv(summary_path, index=False)
print(f"Saved: {summary_path}  ({len(df)} rows)")

# Top 20 candidates
top20_cols = ["sample","gbk_file","scaffold","bgc_type","product_all","category",
              "start","end","length","contig_edge","region_number","cand_cluster_numbers",
              "cds_count","genes","orig_start","orig_end","detection_rule","score"]
top20_path = os.path.join(OUT_DIR, "top_bgc_candidates.csv")
top20[top20_cols].to_csv(top20_path, index=False)
print(f"Saved: {top20_path}  (top 20 candidates)")

# Sample summary
sample_stats_path = os.path.join(OUT_DIR, "sample_summary.csv")
sample_stats.to_csv(sample_stats_path)
print(f"Saved: {sample_stats_path}")

# Statistics text
stats_path = os.path.join(OUT_DIR, "bgc_statistics.txt")
with open(stats_path, "w") as fh:
    fh.write("antiSMASH BGC Analysis — Global Statistics\n")
    fh.write("="*70 + "\n\n")
    fh.write(f"Input directory : {INPUT_DIR}\n")
    fh.write(f"Total BGCs     : {len(df)}\n")
    fh.write(f"Unique samples : {df['sample'].nunique()}\n")
    fh.write(f"Files scanned  : {len(region_files)}\n\n")
    fh.write("BGC Type Distribution:\n")
    fh.write(df['bgc_type'].value_counts().to_string() + "\n\n")
    fh.write("Category Distribution:\n")
    fh.write(df['category'].value_counts().to_string() + "\n\n")
    fh.write("Contig Edge Summary:\n")
    fh.write(f"  Complete (not at edge): {(~df['contig_edge']).sum()}\n")
    fh.write(f"  Partial  (at contig edge): {df['contig_edge'].sum()}\n\n")
    fh.write("Length Statistics (bp):\n")
    fh.write(df['length'].describe().to_string() + "\n\n")
    fh.write("Per-Sample Summary:\n")
    fh.write(sample_stats.to_string() + "\n")
print(f"Saved: {stats_path}")

# ── Step 8: Final Report ──────────────────────────────────────────────────────
print("\n" + "="*70)
print("FINAL REPORT")
print("="*70)
print(f"Input directory : {INPUT_DIR}")
print(f"Output directory: {OUT_DIR}")
print(f"Total files scanned  : {len(region_files)}")
print(f"Total BGCs found     : {len(df)}")
print(f"Unique samples      : {df['sample'].nunique()}")
print(f"Top BGC type        : {df['bgc_type'].value_counts().idxmax()} ({df['bgc_type'].value_counts().max()} BGCs)")
print(f"Top category        : {df['category'].value_counts().idxmax()} ({df['category'].value_counts().max()} BGCs)")
print(f"Complete BGCs      : {(~df['contig_edge']).sum()} / {len(df)}")
print(f"Partial BGCs       : {df['contig_edge'].sum()} / {len(df)}")
print(f"Max BGC length     : {df['length'].max():,} bp")
print(f"Mean BGC length    : {df['length'].mean():,.1f} bp")
print(f"\nTop 20 candidates saved to: {top20_path}")
print(f"Full summary saved to:     {summary_path}")
print("\nDone.")