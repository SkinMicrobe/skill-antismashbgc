#!/usr/bin/env python3
"""
AntiSMASH BGC (Biosynthetic Gene Cluster) Analysis Pipeline
Parses .region*.gbk files from antiSMASH output, generates summary tables,
statistics, high-value BGC candidate identification, and visualizations.
"""

import os
import re
import csv
import glob
import textwrap
from collections import defaultdict, Counter
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
import numpy as np
import pandas as pd
import seaborn as sns

# ============================================================
# 1. DATA STRUCTURES & PARSING
# ============================================================

def parse_region_file(filepath):
    """Parse a single antiSMASH region GBK file and extract key info."""
    basename = os.path.basename(filepath)
    dirname = os.path.basename(os.path.dirname(filepath))

    with open(filepath, 'r') as f:
        content = f.read()

    # --- LENGTH ---
    length_match = re.search(r'LOCUS\s+\S+\s+(\d+) bp', content)
    region_length = int(length_match.group(1)) if length_match else 0

    # --- ORIG START / ORIG END ---
    start_match = re.search(r'Orig\. start\s+::\s+(\d+)', content)
    end_match = re.search(r'Orig\. end\s+::\s+(\d+)', content)
    orig_start = int(start_match.group(1)) if start_match else 0
    orig_end = int(end_match.group(1)) if end_match else 0

    # --- CONTIG EDGE ---
    edge_match = re.search(r'/contig_edge="(True|False)"', content)
    contig_edge = edge_match.group(1) if edge_match else 'Unknown'

    # --- PRODUCT TYPES from region feature ---
    region_products = re.findall(r'     region\s+[^/]*/product="([^"]+)"', content)
    region_products = list(dict.fromkeys(region_products))  # unique, preserve order

    # --- MULTI (coverage/depth indicator) ---
    multi_match = re.search(r'multi=([\d.]+)', content)
    multi = float(multi_match.group(1)) if multi_match else 0.0

    # --- CANDIDATE CLUSTER KIND ---
    kind_match = re.search(r'/kind="([^"]+)"', content)
    cluster_kind = kind_match.group(1) if kind_match else 'Unknown'

    # --- EXTRACTION NOTE ---
    note_match = re.search(r'NOTE\s+::\s+This is a single region extracted from a larger record!', content)
    is_extracted = bool(note_match)

    # --- DETECTION RULES (simplified) ---
    rule_matches = re.findall(r'/rules="([^"]+)"', content)
    detection_rules = '; '.join(rule_matches) if rule_matches else ''

    # --- LOCUS TAG (first CDS) ---
    locus_match = re.search(r'/locus_tag="([^"]+)"', content)
    first_locus = locus_match.group(1) if locus_match else ''

    return {
        'sample': dirname,
        'file': basename,
        'contig': basename.split('.region')[0],
        'region_num': re.search(r'region(\d+)', basename).group(1) if re.search(r'region(\d+)', basename) else '1',
        'region_length': region_length,
        'orig_start': orig_start,
        'orig_end': orig_end,
        'contig_edge': contig_edge,
        'products': region_products,
        'product_str': ';'.join(region_products),
        'multi': multi,
        'cluster_kind': cluster_kind,
        'is_extracted': is_extracted,
        'detection_rules': detection_rules,
        'first_locus': first_locus,
    }


# BGC type categorization
BGC_CATEGORIES = {
    'NRPS': ['NRPS'],
    'PKS': ['T1PKS', 'T2PKS', 'T3PKS', 'PKS', 'hybrid PKS'],
    'RiPP': ['RiPP-like', 'lanthipeptide-class-i', 'lanthipeptide-class-ii',
             'lanthipeptide-class-iii', 'lanthipeptide-class-iv', 'lanthipeptide-class-v',
             'RRE-containing', 'RRE_class', 'RaS-RiPP', 'azole-containing-RiPP',
             'Lanthipeptide', 'Bacteriocin', 'Microcin', 'head_to_tail',
             'thiopeptide', 'cyanobactin', 'lasso peptide', 'glycocin'],
    'Terpene': ['terpene', 'terpene-precursor'],
    'Siderophore': ['NI-siderophore', 'siderophore'],
    'Metallophore': ['opine-like-metallophore', 'other-metallophore', 'metallophore'],
    'Autoinducer': ['cyclic-lactone-autoinducer', 'autoinducer'],
    'Ectoine': ['ectoine'],
    'Other': ['other', 'hypothetical'],
}


def categorize_bgc(product_str):
    """Map product types to BGC categories."""
    types = product_str.split(';')
    cats = set()
    for t in types:
        t = t.strip()
        for cat, keywords in BGC_CATEGORIES.items():
            for kw in keywords:
                if kw.lower() in t.lower() or t.lower() in kw.lower():
                    cats.add(cat)
        if not any(kw.lower() in t.lower() or t.lower() in kw.lower()
                   for cat_kw in BGC_CATEGORIES.values() for kw in cat_kw):
            cats.add(f'Other:{t}')
    return sorted(cats) if cats else ['Other']


# ============================================================
# 2. PARSE ALL REGION FILES
# ============================================================

BASE_DIR = '/mnt/cephfs/s2z2/SProject/02-meta/13-metabolism/claude/data/3-antismash'
OUTPUT_DIR = '/home/com4/.claude/skills/antismash-bgc/workspace/iteration-1/eval-0_without_skill/outputs'

region_files = []
for sample_dir in sorted(os.listdir(BASE_DIR)):
    sample_path = os.path.join(BASE_DIR, sample_dir)
    if not os.path.isdir(sample_path):
        continue
    gbk_files = sorted(glob.glob(os.path.join(sample_path, '*.region*.gbk')))
    for f in gbk_files:
        region_files.append(f)

print(f"Found {len(region_files)} region files across all samples")

parsed_records = []
for f in region_files:
    rec = parse_region_file(f)
    rec['categories'] = categorize_bgc(rec['product_str'])
    rec['primary_category'] = rec['categories'][0] if rec['categories'] else 'Other'
    rec['is_complete'] = rec['contig_edge'] == 'True' and rec['region_length'] > 2000
    rec['is_large'] = rec['region_length'] > 10000
    rec['high_multiplicity'] = rec['multi'] >= 10.0
    parsed_records.append(rec)

# ============================================================
# 3. GENERATE BGC SUMMARY TABLE (bgc_summary.csv)
# ============================================================

summary_rows = []
for rec in parsed_records:
    summary_rows.append({
        'sample': rec['sample'],
        'contig': rec['contig'],
        'region_file': rec['file'],
        'region_number': rec['region_num'],
        'BGC_type': rec['product_str'],
        'BGC_categories': ';'.join(rec['categories']),
        'primary_category': rec['primary_category'],
        'region_length_bp': rec['region_length'],
        'orig_start': rec['orig_start'],
        'orig_end': rec['orig_end'],
        'contig_edge': rec['contig_edge'],
        'multiplicity': rec['multi'],
        'cluster_kind': rec['cluster_kind'],
        'is_complete': rec['is_complete'],
        'is_large': rec['is_large'],
        'high_multiplicity': rec['high_multiplicity'],
        'first_locus': rec['first_locus'],
        'detection_rules': rec['detection_rules'][:200] if rec['detection_rules'] else '',
    })

df_summary = pd.DataFrame(summary_rows)
df_summary = df_summary.sort_values(['sample', 'contig', 'region_number'])
df_summary.to_csv(os.path.join(OUTPUT_DIR, 'bgc_summary.csv'), index=False)
print(f"Saved bgc_summary.csv ({len(df_summary)} BGC records)")

# ============================================================
# 4. GENERATE STATISTICS (bgc_statistics.txt)
# ============================================================

n_total = len(parsed_records)
n_samples = len(set(r['sample'] for r in parsed_records))
n_complete = sum(1 for r in parsed_records if r['is_complete'])
n_large = sum(1 for r in parsed_records if r['is_large'])

# BGC type distribution
type_counter = Counter(r['product_str'] for r in parsed_records)
# Primary category distribution
cat_counter = Counter(r['primary_category'] for r in parsed_records)
# Per-sample counts
sample_counts = Counter(r['sample'] for r in parsed_records)

# Per-sample x BGC-type matrix
sample_types = sorted(set(r['sample'] for r in parsed_records))
all_types = sorted(set(r['product_str'] for r in parsed_records))
matrix_data = defaultdict(lambda: defaultdict(int))
for rec in parsed_records:
    matrix_data[rec['sample']][rec['product_str']] += 1

stats_lines = [
    "=" * 70,
    "AntiSMASH BGC Analysis Statistics",
    "=" * 70,
    "",
    "OVERVIEW",
    "-" * 40,
    f"  Total BGC records:           {n_total}",
    f"  Total samples analyzed:      {n_samples}",
    f"  Samples with BGCs:           {len(sample_counts)}",
    f"  Complete BGCs (edge=True):   {n_complete} ({n_complete/n_total*100:.1f}%)",
    f"  Large BGCs (>10kb):           {n_large} ({n_large/n_total*100:.1f}%)",
    f"  Average BGCs per sample:     {n_total/n_samples:.1f}",
    "",
    "PER-SAMPLE BGC COUNTS",
    "-" * 40,
]
for sample, count in sorted(sample_counts.items()):
    stats_lines.append(f"  {sample}: {count}")

stats_lines += [
    "",
    "BGC TYPE DISTRIBUTION (by product type)",
    "-" * 40,
]
for btype, count in sorted(type_counter.items(), key=lambda x: -x[1]):
    stats_lines.append(f"  {btype}: {count}")

stats_lines += [
    "",
    "PRIMARY CATEGORY DISTRIBUTION",
    "-" * 40,
]
for cat, count in sorted(cat_counter.items(), key=lambda x: -x[1]):
    stats_lines.append(f"  {cat}: {count}")

stats_lines += [
    "",
    "HIGH-VALUE BGC IDENTIFICATION CRITERIA",
    "-" * 40,
    "  Criteria applied for ranking:",
    "  1. Region length > 10,000 bp (large, complex clusters)",
    "  2. Contig edge = True (complete, not truncated at contig ends)",
    "  3. Multiplicity >= 10x (high coverage, reliable)",
    "  4. Product type (NRPS/PKS/RiPP/Terpene priority)",
    "",
    "HIGH-VALUE BGC RANKING (Top 20 by composite score)",
    "-" * 40,
]

# Compute composite scores
def composite_score(rec):
    score = 0
    score += 5 if rec['region_length'] > 10000 else 0
    score += 3 if rec['region_length'] > 20000 else 0
    score += 5 if rec['is_complete'] else 0
    score += 2 if rec['high_multiplicity'] else 0
    score += 4 if 'NRPS' in rec['product_str'] else 0
    score += 4 if 'PKS' in rec['product_str'] else 0
    score += 3 if 'lanthipeptide' in rec['product_str'] else 0
    score += 3 if 'RiPP' in rec['product_str'] and 'RiPP-like' != rec['product_str'] else 0
    score += 2 if 'Siderophore' in rec['product_str'] else 0
    score += 2 if 'opine' in rec['product_str'] else 0
    score += 2 if 'terpene' in rec['product_str'] and rec['region_length'] > 10000 else 0
    score += rec['region_length'] / 50000.0  # slight boost for larger size
    return score

for rec in parsed_records:
    rec['composite_score'] = composite_score(rec)

ranked = sorted(parsed_records, key=lambda x: -x['composite_score'])
for i, rec in enumerate(ranked[:20], 1):
    stats_lines.append(
        f"  {i:2d}. {rec['sample']}/{rec['file']}"
    )
    stats_lines.append(
        f"      Type: {rec['product_str']} | Category: {rec['primary_category']} | "
        f"Length: {rec['region_length']:,} bp | Edge: {rec['contig_edge']} | "
        f"Multi: {rec['multi']:.2f}x | Score: {rec['composite_score']:.1f}"
    )

stats_lines += [
    "",
    "=" * 70,
    "Generated by antiSMASH BGC Analysis Pipeline",
    "=" * 70,
]

with open(os.path.join(OUTPUT_DIR, 'bgc_statistics.txt'), 'w') as f:
    f.write('\n'.join(stats_lines))
print(f"Saved bgc_statistics.txt")

# ============================================================
# 5. GENERATE TOP BGC CANDIDATES TABLE (top_bgc_candidates.csv)
# ============================================================

top_rows = []
for i, rec in enumerate(ranked[:30], 1):
    top_rows.append({
        'rank': i,
        'sample': rec['sample'],
        'contig': rec['contig'],
        'region_file': rec['file'],
        'BGC_type': rec['product_str'],
        'primary_category': rec['primary_category'],
        'region_length_bp': rec['region_length'],
        'orig_start': rec['orig_start'],
        'orig_end': rec['orig_end'],
        'contig_edge': rec['contig_edge'],
        'multiplicity': rec['multi'],
        'is_complete': rec['is_complete'],
        'is_large': rec['is_large'],
        'high_multiplicity': rec['high_multiplicity'],
        'composite_score': round(rec['composite_score'], 2),
        'high_value_reasons': '; '.join([
            'Large' if rec['is_large'] else '',
            'Complete' if rec['is_complete'] else '',
            'HighCov' if rec['high_multiplicity'] else '',
            rec['primary_category'],
        ]).strip('; '),
    })

df_top = pd.DataFrame(top_rows)
df_top.to_csv(os.path.join(OUTPUT_DIR, 'top_bgc_candidates.csv'), index=False)
print(f"Saved top_bgc_candidates.csv ({len(df_top)} candidates)")

# ============================================================
# 6. SAMPLE x BGC-TYPE MATRIX (sample_bgctype_matrix.csv)
# ============================================================

df_matrix = pd.DataFrame(matrix_data).T.fillna(0).astype(int)
df_matrix = df_matrix.reindex(sorted(df_matrix.index))
df_matrix.columns = df_matrix.columns.map(lambda x: x[:50])
df_matrix.to_csv(os.path.join(OUTPUT_DIR, 'sample_bgctype_matrix.csv'))
print(f"Saved sample_bgctype_matrix.csv ({df_matrix.shape[0]} samples x {df_matrix.shape[1]} types)")

# ============================================================
# 7. VISUALIZATIONS
# ============================================================

# Color palettes
CAT_PALETTE = {
    'NRPS': '#E63946', 'PKS': '#F4A261', 'RiPP': '#2A9D8F',
    'Terpene': '#457B9D', 'Siderophore': '#9B5DE5', 'Metallophore': '#8338EC',
    'Autoinducer': '#F72585', 'Ectoine': '#B5179E', 'Other': '#ADB5BD',
    'Other:NRPS-like': '#D4A373', 'Other:RRE-containing': '#06D6A0',
    'Other:RaS-RiPP': '#1B9AAA', 'Other:azole-containing-RiPP': '#EF476F',
}

SAMPLE_COLORS = [
    '#264653', '#2A9D8F', '#E9C46A', '#F4A261', '#E76F51',
    '#457B9D', '#2A9D8F', '#E9C46A', '#F4A261', '#E76F51',
]

plt.rcParams.update({
    'font.family': 'DejaVu Sans',
    'axes.spines.top': False,
    'axes.spines.right': False,
    'axes.grid': True,
    'grid.alpha': 0.3,
    'axes.titlesize': 14,
    'axes.labelsize': 12,
    'xtick.labelsize': 9,
    'ytick.labelsize': 10,
    'legend.fontsize': 9,
    'figure.dpi': 150,
})

# --- Figure 1: BGC Type Distribution Bar Chart ---
fig1, ax1 = plt.subplots(figsize=(14, 7))

# Use primary category for cleaner display
cat_df = df_summary.groupby('primary_category').size().sort_values(ascending=True)
# Map colors
bar_colors = [CAT_PALETTE.get(c, '#ADB5BD') for c in cat_df.index]

bars = ax1.barh(cat_df.index, cat_df.values, color=bar_colors, edgecolor='white',
                linewidth=0.5, height=0.7)

# Add value labels
for bar, val in zip(bars, cat_df.values):
    ax1.text(val + 0.5, bar.get_y() + bar.get_height() / 2, f'{val}',
             va='center', ha='left', fontsize=11, fontweight='bold', color='#333333')

ax1.set_xlabel('Number of BGC Regions', fontsize=12)
ax1.set_ylabel('BGC Type (Primary Category)', fontsize=12)
ax1.set_title('BGC Type Distribution Across 9 Samples\n(antiSMASH v8.0.4)', fontsize=14, fontweight='bold', pad=12)
ax1.set_xlim(0, cat_df.max() * 1.18)
ax1.grid(axis='x', alpha=0.3)

# Add legend patches
legend_patches = [mpatches.Patch(color=CAT_PALETTE.get(c, '#ADB5BD'), label=c)
                  for c in cat_df.index if c in CAT_PALETTE]
ax1.legend(handles=legend_patches, loc='lower right', framealpha=0.9,
           title='BGC Category', title_fontsize=10)

plt.tight_layout()
fig1.savefig(os.path.join(OUTPUT_DIR, 'bgc_type_distribution.png'), dpi=150, bbox_inches='tight')
plt.close(fig1)
print("Saved bgc_type_distribution.png")

# --- Figure 2: Sample x BGC Type Heatmap ---
fig2, ax2 = plt.subplots(figsize=(16, 6))

# Use primary category for heatmap
sample_cat_matrix = df_summary.groupby(['sample', 'primary_category']).size().unstack(fill_value=0)
# Sort columns by total abundance
sample_cat_matrix = sample_cat_matrix.loc[:, sample_cat_matrix.sum().sort_values(ascending=False).index]
sample_cat_matrix = sample_cat_matrix.loc[sorted(sample_cat_matrix.index)]

# Annotate with values
hm = sns.heatmap(sample_cat_matrix, ax=ax2, annot=True, fmt='d', cmap='YlOrRd',
                 linewidths=0.5, linecolor='#f0f0f0', cbar_kws={'label': 'BGC Count'})
ax2.set_xlabel('BGC Type (Primary Category)', fontsize=12)
ax2.set_ylabel('Sample', fontsize=12)
ax2.set_title('BGC Type Distribution Heatmap: Samples vs. BGC Categories', fontsize=14, fontweight='bold', pad=12)
plt.setp(ax2.xaxis.get_majorticklabels(), rotation=45, ha='right', fontsize=9)
plt.setp(ax2.yaxis.get_majorticklabels(), fontsize=9)

plt.tight_layout()
fig2.savefig(os.path.join(OUTPUT_DIR, 'bgc_heatmap.png'), dpi=150, bbox_inches='tight')
plt.close(fig2)
print("Saved bgc_heatmap.png")

# --- Figure 3: Pie / Donut Chart by Category ---
fig3, ax3 = plt.subplots(figsize=(10, 10))

cat_counts = df_summary['primary_category'].value_counts()
# Group small categories (<3%) as "Other"
threshold = cat_counts.sum() * 0.03
main_cats = cat_counts[cat_counts >= threshold]
if cat_counts.sum() > main_cats.sum():
    main_cats['Other'] = cat_counts[cat_counts < threshold].sum()

pie_colors = [CAT_PALETTE.get(c, '#ADB5BD') for c in main_cats.index]

wedges, texts, autotexts = ax3.pie(
    main_cats.values,
    labels=None,
    colors=pie_colors,
    autopct=lambda p: f'{p:.1f}%' if p > 3 else '',
    startangle=90,
    wedgeprops=dict(width=0.55, edgecolor='white', linewidth=1.5),
    pctdistance=0.75,
)

# Centre label
centre_circle = plt.Circle((0, 0), 0.38, fc='white')
ax3.add_artist(centre_circle)
ax3.text(0, 0, f'Total\n{n_total}\nBGCs', ha='center', va='center',
         fontsize=14, fontweight='bold', color='#333333')

# Legend
legend_labels = [f'{c} ({v}, {v/n_total*100:.1f}%)' for c, v in zip(main_cats.index, main_cats.values)]
ax3.legend(wedges, legend_labels, loc='center left', bbox_to_anchor=(1.0, 0.5),
           framealpha=0.9, title='BGC Category', title_fontsize=10, fontsize=10)

ax3.set_title('BGC Category Distribution\n(Donut Chart)', fontsize=14, fontweight='bold', pad=12)

plt.tight_layout()
fig3.savefig(os.path.join(OUTPUT_DIR, 'bgc_category_pie.png'), dpi=150, bbox_inches='tight')
plt.close(fig3)
print("Saved bgc_category_pie.png")

# --- Additional: Stacked Bar Chart per sample ---
fig4, ax4 = plt.subplots(figsize=(16, 7))
stacked_df = df_summary.groupby(['sample', 'primary_category']).size().unstack(fill_value=0)
stacked_df = stacked_df.loc[sorted(stacked_df.index)]
stacked_df = stacked_df.loc[:, stacked_df.sum().sort_values(ascending=False).index]

stacked_df.plot(kind='bar', stacked=True, ax=ax4,
                color=[CAT_PALETTE.get(c, '#ADB5BD') for c in stacked_df.columns],
                edgecolor='white', linewidth=0.3, width=0.7)

ax4.set_xlabel('Sample', fontsize=12)
ax4.set_ylabel('Number of BGC Regions', fontsize=12)
ax4.set_title('BGC Category Stacked Bar Chart by Sample', fontsize=14, fontweight='bold', pad=12)
ax4.legend(title='Category', bbox_to_anchor=(1.01, 1), loc='upper left',
           framealpha=0.9, fontsize=8, title_fontsize=9)
plt.setp(ax4.xaxis.get_majorticklabels(), rotation=45, ha='right', fontsize=8)
ax4.grid(axis='y', alpha=0.3)

plt.tight_layout()
stacked_png = os.path.join(OUTPUT_DIR, 'bgc_stacked_bar.png')
fig4.savefig(stacked_png, dpi=150, bbox_inches='tight')
plt.close(fig4)
print(f"Saved bgc_stacked_bar.png")

# --- Additional: BGC Length Distribution Histogram ---
fig5, ax5 = plt.subplots(figsize=(12, 6))
lengths = df_summary['region_length_bp']
colors = [CAT_PALETTE.get(c, '#ADB5BD') for c in df_summary['primary_category']]

ax5.hist(lengths, bins=50, color='#457B9D', alpha=0.7, edgecolor='white')
ax5.axvline(lengths.median(), color='#E63946', linestyle='--', linewidth=2,
            label=f'Median: {lengths.median():,.0f} bp')
ax5.axvline(10000, color='#F4A261', linestyle=':', linewidth=2,
            label='Large BGC threshold: 10,000 bp')
ax5.set_xlabel('Region Length (bp)', fontsize=12)
ax5.set_ylabel('Frequency', fontsize=12)
ax5.set_title('BGC Region Length Distribution', fontsize=14, fontweight='bold', pad=12)
ax5.legend(fontsize=10)
ax5.grid(axis='y', alpha=0.3)
ax5.set_xlim(0, lengths.quantile(0.98))

plt.tight_layout()
fig5.savefig(os.path.join(OUTPUT_DIR, 'bgc_length_histogram.png'), dpi=150, bbox_inches='tight')
plt.close(fig5)
print("Saved bgc_length_histogram.png")

# ============================================================
# 8. FINAL SUMMARY PRINT
# ============================================================
print("\n" + "=" * 60)
print("ANALYSIS COMPLETE")
print("=" * 60)
print(f"  Total BGC records:    {n_total}")
print(f"  Samples:              {n_samples}")
print(f"  BGC types found:      {len(type_counter)}")
print(f"  Categories found:     {len(cat_counter)}")
print(f"  Complete BGCs:        {n_complete} ({n_complete/n_total*100:.1f}%)")
print(f"  Large BGCs (>10kb):   {n_large} ({n_large/n_total*100:.1f}%)")
print(f"\nOutputs saved to: {OUTPUT_DIR}")
for fname in os.listdir(OUTPUT_DIR):
    fpath = os.path.join(OUTPUT_DIR, fname)
    if fname != '.placeholder':
        size = os.path.getsize(fpath)
        print(f"  - {fname} ({size:,} bytes)")
print("=" * 60)
