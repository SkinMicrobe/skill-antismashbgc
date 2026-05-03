import pandas as pd
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
from matplotlib.patches import Patch
import seaborn as sns

OUTPUT = "/home/com4/.claude/skills/antismash-bgc/workspace/iteration-1/eval-1_with_skill/outputs"

df = pd.read_csv(f"{OUTPUT}/bgc_summary.csv")

CATEGORY_MAP = {
    't1pks': 'PKS',
    'nrps': 'NRPS',
    'nrps-like': 'NRPS',
    'bacteriocin': 'RiPP',
    'lasso peptide': 'RiPP',
    'lanthipeptide-class-i': 'RiPP',
    'ni-siderophore': 'Siderophore',
    'siderophore': 'Siderophore',
    'terpene': 'Terpene',
    'terpene-precursor': 'Terpene',
    'transatpks': 'PKS',
    'arylpolyene': 'Other',
    'hserlactone': 'Other',
    'indole': 'Indole',
}

CATEGORY_COLORS = {
    'PKS': '#E41A1C',
    'NRPS': '#377EB8',
    'RiPP': '#4DAF4A',
    'Siderophore': '#984EA3',
    'Terpene': '#FF7F00',
    'Indole': '#A65628',
    'Other': '#999999',
}

# Figure 1: BGC Type Distribution Bar Chart (colored by category)
type_counts = df['bgc_type'].value_counts().reset_index()
type_counts.columns = ['bgc_type', 'count']
type_counts['category'] = type_counts['bgc_type'].map(CATEGORY_MAP)
type_counts['color'] = type_counts['category'].map(CATEGORY_COLORS)
type_counts = type_counts.sort_values('count', ascending=True)

fig, ax = plt.subplots(figsize=(12, 6))
bars = ax.barh(type_counts['bgc_type'], type_counts['count'], color=type_counts['color'], edgecolor='white', linewidth=0.5)
for bar, val in zip(bars, type_counts['count']):
    ax.text(val + 0.05, bar.get_y() + bar.get_height()/2, str(val), va='center', ha='left', fontsize=9, fontweight='bold')
ax.set_xlabel('Count', fontsize=11)
ax.set_ylabel('BGC Type', fontsize=11)
ax.set_title('Distribution of BGC Types Across All Samples', fontsize=13, fontweight='bold')
ax.set_xlim(0, type_counts['count'].max() + 0.6)
legend_patches = [Patch(facecolor=c, edgecolor='white', label=k) for k, c in sorted(CATEGORY_COLORS.items())]
ax.legend(handles=legend_patches, title='Category', loc='lower right', fontsize=9)
ax.grid(axis='x', linestyle='--', alpha=0.3)
plt.tight_layout()
plt.savefig(f"{OUTPUT}/bgc_type_distribution.png", dpi=150, bbox_inches='tight')
plt.savefig(f"{OUTPUT}/bgc_type_distribution.pdf", bbox_inches='tight')
plt.close()
print("Figure 1 saved.")

# Figure 2: Sample x BGC Type Heatmap
matrix = pd.read_csv(f"{OUTPUT}/sample_bgctype_matrix.csv")
matrix = matrix.set_index('sample')
if 'total' in matrix.columns:
    matrix = matrix.drop(columns=['total'])
matrix = matrix.astype(float)
fig, ax = plt.subplots(figsize=(14, 5))
sns.heatmap(matrix, annot=True, fmt='d', cmap='YlOrRd', linewidths=0.5,
            linecolor='white', ax=ax, cbar_kws={'label': 'BGC Count'})
ax.set_title('BGC Type Distribution per Sample', fontsize=13, fontweight='bold')
ax.set_xlabel('BGC Type', fontsize=11)
ax.set_ylabel('Sample', fontsize=11)
plt.xticks(rotation=45, ha='right')
plt.tight_layout()
plt.savefig(f"{OUTPUT}/bgc_heatmap.png", dpi=150, bbox_inches='tight')
plt.savefig(f"{OUTPUT}/bgc_heatmap.pdf", bbox_inches='tight')
plt.close()
print("Figure 2 saved.")

# Figure 3: Category Donut Chart
cat_counts = df['category'].value_counts()
cat_colors = [CATEGORY_COLORS.get(c, '#999999') for c in cat_counts.index]
fig, ax = plt.subplots(figsize=(9, 9))
wedges, texts, autotexts = ax.pie(
    cat_counts.values,
    labels=cat_counts.index,
    autopct='%1.1f%%',
    colors=cat_colors,
    wedgeprops=dict(width=0.5),
    startangle=90,
    pctdistance=0.8,
)
for autotext in autotexts:
    autotext.set_fontsize(10)
    autotext.set_fontweight('bold')
for text in texts:
    text.set_fontsize(11)
ax.set_title('Broad Category Distribution of BGCs', fontsize=14, fontweight='bold', pad=20)
centre_circle = plt.Circle((0, 0), 0.35, fc='white')
ax.add_patch(centre_circle)
ax.text(0, 0, f'Total\n{cat_counts.sum()}\nBGCs', ha='center', va='center', fontsize=12, fontweight='bold')
plt.tight_layout()
plt.savefig(f"{OUTPUT}/bgc_category_pie.png", dpi=150, bbox_inches='tight')
plt.close()
print("Figure 3 saved.")
print("All figures generated successfully.")