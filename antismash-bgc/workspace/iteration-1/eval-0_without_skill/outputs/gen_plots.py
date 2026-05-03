#!/usr/bin/env python3
"""Generate antiSMASH BGC visualization plots."""
import os, sys
os.environ['MPLBACKEND'] = 'Agg'
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
import numpy as np
import pandas as pd
import seaborn as sns
from collections import Counter

OUT = '/home/com4/.claude/skills/antismash-bgc/workspace/iteration-1/eval-0_without_skill/outputs'
CAT_PALETTE = {
    'NRPS': '#E63946', 'PKS': '#F4A261', 'RiPP': '#2A9D8F',
    'Terpene': '#457B9D', 'Siderophore': '#9B5DE5', 'Metallophore': '#8338EC',
    'Autoinducer': '#F72585', 'Ectoine': '#B5179E', 'Other': '#ADB5BD',
}
plt.rcParams.update({
    'font.family': 'DejaVu Sans', 'axes.spines.top': False,
    'axes.spines.right': False, 'axes.grid': True, 'grid.alpha': 0.3,
    'figure.dpi': 150,
})

df = pd.read_csv(os.path.join(OUT, 'bgc_summary.csv'))
n_total = len(df)

# --- 1. Bar chart ---
fig1, ax1 = plt.subplots(figsize=(13, 7))
cat_counts = df.groupby('primary_category').size().sort_values(ascending=True)
bar_colors = [CAT_PALETTE.get(c, '#ADB5BD') for c in cat_counts.index]
bars = ax1.barh(cat_counts.index, cat_counts.values, color=bar_colors, height=0.65, edgecolor='white', linewidth=0.5)
for bar, val in zip(bars, cat_counts.values):
    ax1.text(val + 0.5, bar.get_y() + bar.get_height()/2, str(val), va='center', ha='left', fontsize=11, fontweight='bold')
ax1.set_xlabel('Number of BGC Regions', fontsize=12)
ax1.set_ylabel('BGC Type (Primary Category)', fontsize=12)
ax1.set_title('BGC Type Distribution Across 9 Samples\n(antiSMASH v8.0.4)', fontsize=14, fontweight='bold', pad=12)
ax1.set_xlim(0, cat_counts.max() * 1.2)
ax1.grid(axis='x', alpha=0.3)
patches = [mpatches.Patch(color=CAT_PALETTE.get(c, '#ADB5BD'), label=c) for c in cat_counts.index]
ax1.legend(handles=patches, loc='lower right', framealpha=0.9, title='BGC Category')
plt.tight_layout()
fig1.savefig(os.path.join(OUT, 'bgc_type_distribution.png'), dpi=150, bbox_inches='tight')
plt.close(fig1)
print('Saved bgc_type_distribution.png')

# --- 2. Heatmap ---
fig2, ax2 = plt.subplots(figsize=(15, 7))
hm_df = df.groupby(['sample', 'primary_category']).size().unstack(fill_value=0)
hm_df = hm_df.loc[:, hm_df.sum().sort_values(ascending=False).index]
hm_df = hm_df.loc[sorted(hm_df.index)]
sns.heatmap(hm_df, ax=ax2, annot=True, fmt='d', cmap='YlOrRd',
            linewidths=0.5, linecolor='#f0f0f0', cbar_kws={'label': 'BGC Count'})
ax2.set_xlabel('BGC Type (Primary Category)', fontsize=12)
ax2.set_ylabel('Sample', fontsize=12)
ax2.set_title('BGC Type Heatmap: Samples vs. BGC Categories', fontsize=14, fontweight='bold', pad=12)
plt.setp(ax2.xaxis.get_majorticklabels(), rotation=45, ha='right', fontsize=9)
plt.setp(ax2.yaxis.get_majorticklabels(), fontsize=9)
plt.tight_layout()
fig2.savefig(os.path.join(OUT, 'bgc_heatmap.png'), dpi=150, bbox_inches='tight')
plt.close(fig2)
print('Saved bgc_heatmap.png')

# --- 3. Donut chart ---
fig3, ax3 = plt.subplots(figsize=(10, 10))
pie_counts = df['primary_category'].value_counts()
thresh = pie_counts.sum() * 0.03
main_pie = pie_counts[pie_counts >= thresh].copy()
if pie_counts.sum() > main_pie.sum():
    main_pie['Other'] = pie_counts[pie_counts < thresh].sum()
pie_colors = [CAT_PALETTE.get(c, '#ADB5BD') for c in main_pie.index]
wedges, texts, autotexts = ax3.pie(
    main_pie.values, colors=pie_colors,
    autopct=lambda p: f'{p:.1f}%' if p > 3 else '',
    startangle=90, wedgeprops=dict(width=0.55, edgecolor='white', linewidth=1.5), pctdistance=0.75)
centre = plt.Circle((0,0), 0.38, fc='white')
ax3.add_artist(centre)
ax3.text(0, 0, f'Total\n{n_total}\nBGCs', ha='center', va='center', fontsize=14, fontweight='bold')
legend_labels = [f'{c} ({v}, {v/n_total*100:.1f}%)' for c, v in zip(main_pie.index, main_pie.values)]
ax3.legend(wedges, legend_labels, loc='center left', bbox_to_anchor=(1.0, 0.5),
            framealpha=0.9, title='BGC Category', fontsize=10)
ax3.set_title('BGC Category Distribution (Donut Chart)', fontsize=14, fontweight='bold', pad=12)
plt.tight_layout()
fig3.savefig(os.path.join(OUT, 'bgc_category_pie.png'), dpi=150, bbox_inches='tight')
plt.close(fig3)
print('Saved bgc_category_pie.png')

# --- 4. Stacked bar ---
fig4, ax4 = plt.subplots(figsize=(16, 7))
stk = df.groupby(['sample', 'primary_category']).size().unstack(fill_value=0)
stk = stk.loc[sorted(stk.index)]
stk = stk.loc[:, stk.sum().sort_values(ascending=False).index]
stk.plot(kind='bar', stacked=True, ax=ax4,
         color=[CAT_PALETTE.get(c, '#ADB5BD') for c in stk.columns],
         edgecolor='white', linewidth=0.3, width=0.7)
ax4.set_xlabel('Sample', fontsize=12)
ax4.set_ylabel('Number of BGC Regions', fontsize=12)
ax4.set_title('BGC Category Stacked Bar Chart by Sample', fontsize=14, fontweight='bold', pad=12)
ax4.legend(title='Category', bbox_to_anchor=(1.01, 1), loc='upper left', framealpha=0.9, fontsize=8)
plt.setp(ax4.xaxis.get_majorticklabels(), rotation=45, ha='right', fontsize=8)
ax4.grid(axis='y', alpha=0.3)
plt.tight_layout()
fig4.savefig(os.path.join(OUT, 'bgc_stacked_bar.png'), dpi=150, bbox_inches='tight')
plt.close(fig4)
print('Saved bgc_stacked_bar.png')

# --- 5. Length histogram ---
fig5, ax5 = plt.subplots(figsize=(12, 6))
lens = df['region_length_bp']
ax5.hist(lens, bins=40, color='#457B9D', alpha=0.7, edgecolor='white')
ax5.axvline(lens.median(), color='#E63946', linestyle='--', linewidth=2, label=f'Median: {lens.median():,.0f} bp')
ax5.axvline(10000, color='#F4A261', linestyle=':', linewidth=2, label='Large threshold: 10,000 bp')
ax5.set_xlabel('Region Length (bp)', fontsize=12)
ax5.set_ylabel('Frequency', fontsize=12)
ax5.set_title('BGC Region Length Distribution', fontsize=14, fontweight='bold', pad=12)
ax5.legend(fontsize=10)
ax5.grid(axis='y', alpha=0.3)
ax5.set_xlim(0, lens.quantile(0.98))
plt.tight_layout()
fig5.savefig(os.path.join(OUT, 'bgc_length_histogram.png'), dpi=150, bbox_inches='tight')
plt.close(fig5)
print('Saved bgc_length_histogram.png')

print('\nAll plots generated successfully.')
