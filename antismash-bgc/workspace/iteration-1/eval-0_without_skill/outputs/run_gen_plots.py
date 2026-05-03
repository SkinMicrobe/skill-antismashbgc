#!/usr/bin/env python3
"""Plot generator using matplotlib with Agg backend."""
import sys, os, io
sys.path.insert(0, '/home/com4/.claude/skills/antismash-bgc/workspace/iteration-1/eval-0_without_skill/outputs')

os.environ['MPLBACKEND'] = 'Agg'

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
import numpy as np
import pandas as pd
import seaborn as sns
from collections import defaultdict, Counter

OUT = '/home/com4/.claude/skills/antismash-bgc/workspace/iteration-1/eval-0_without_skill/outputs'
CAT_PALETTE = {
    'NRPS': '#E63946', 'PKS': '#F4A261', 'RiPP': '#2A9D8F',
    'Terpene': '#457B9D', 'Siderophore': '#9B5DE5', 'Metallophore': '#8338EC',
    'Autoinducer': '#F72585', 'Ectoine': '#B5179E', 'Other': '#ADB5BD',
}
plt.rcParams.update({'font.family': 'DejaVu Sans', 'axes.spines.top': False,
    'axes.spines.right': False, 'axes.grid': True, 'grid.alpha': 0.3, 'figure.dpi': 150})

df = pd.read_csv(os.path.join(OUT, 'bgc_summary.csv'))
n_total = len(df)
print(f'Loaded {n_total} BGC records from bgc_summary.csv')

# 1. Bar chart
fig, ax = plt.subplots(figsize=(13, 7))
cc = df.groupby('primary_category').size().sort_values(ascending=True)
bc = [CAT_PALETTE.get(c, '#ADB5BD') for c in cc.index]
bars = ax.barh(cc.index, cc.values, color=bc, height=0.65, edgecolor='white', linewidth=0.5)
for b, v in zip(bars, cc.values):
    ax.text(v + 0.5, b.get_y() + b.get_height()/2, str(v), va='center', ha='left', fontsize=11, fontweight='bold')
ax.set_xlabel('Number of BGC Regions', fontsize=12)
ax.set_ylabel('BGC Type (Primary Category)', fontsize=12)
ax.set_title('BGC Type Distribution Across 9 Samples\n(antiSMASH v8.0.4)', fontsize=14, fontweight='bold', pad=12)
ax.set_xlim(0, cc.max() * 1.2)
ax.grid(axis='x', alpha=0.3)
patches = [mpatches.Patch(color=CAT_PALETTE.get(c, '#ADB5BD'), label=c) for c in cc.index]
ax.legend(handles=patches, loc='lower right', framealpha=0.9, title='BGC Category')
plt.tight_layout()
fig.savefig(os.path.join(OUT, 'bgc_type_distribution.png'), dpi=150, bbox_inches='tight')
plt.close(fig)
print('1/5 bgc_type_distribution.png')

# 2. Heatmap
fig, ax = plt.subplots(figsize=(15, 7))
hm = df.groupby(['sample', 'primary_category']).size().unstack(fill_value=0)
hm = hm.loc[:, hm.sum().sort_values(ascending=False).index]
hm = hm.loc[sorted(hm.index)]
sns.heatmap(hm, ax=ax, annot=True, fmt='d', cmap='YlOrRd', linewidths=0.5, linecolor='#f0f0f0', cbar_kws={'label': 'BGC Count'})
ax.set_xlabel('BGC Type (Primary Category)', fontsize=12)
ax.set_ylabel('Sample', fontsize=12)
ax.set_title('BGC Type Heatmap: Samples vs. BGC Categories', fontsize=14, fontweight='bold', pad=12)
plt.setp(ax.xaxis.get_majorticklabels(), rotation=45, ha='right', fontsize=9)
plt.setp(ax.yaxis.get_majorticklabels(), fontsize=9)
plt.tight_layout()
fig.savefig(os.path.join(OUT, 'bgc_heatmap.png'), dpi=150, bbox_inches='tight')
plt.close(fig)
print('2/5 bgc_heatmap.png')

# 3. Donut
fig, ax = plt.subplots(figsize=(10, 10))
pc = df['primary_category'].value_counts()
th = pc.sum() * 0.03
mp = pc[pc >= th].copy()
if pc.sum() > mp.sum():
    mp['Other'] = pc[pc < th].sum()
pc2 = [CAT_PALETTE.get(c, '#ADB5BD') for c in mp.index]
wedges, _, _ = ax.pie(mp.values, colors=pc2, autopct=lambda p: f'{p:.1f}%' if p > 3 else '',
    startangle=90, wedgeprops=dict(width=0.55, edgecolor='white', linewidth=1.5), pctdistance=0.75)
ax.add_artist(plt.Circle((0,0), 0.38, fc='white'))
ax.text(0, 0, f'Total\n{n_total}\nBGCs', ha='center', va='center', fontsize=14, fontweight='bold')
ll = [f'{c} ({v}, {v/n_total*100:.1f}%)' for c, v in zip(mp.index, mp.values)]
ax.legend(wedges, ll, loc='center left', bbox_to_anchor=(1.0, 0.5), framealpha=0.9, title='BGC Category', fontsize=10)
ax.set_title('BGC Category Distribution (Donut Chart)', fontsize=14, fontweight='bold', pad=12)
plt.tight_layout()
fig.savefig(os.path.join(OUT, 'bgc_category_pie.png'), dpi=150, bbox_inches='tight')
plt.close(fig)
print('3/5 bgc_category_pie.png')

# 4. Stacked bar
fig, ax = plt.subplots(figsize=(16, 7))
sk = df.groupby(['sample', 'primary_category']).size().unstack(fill_value=0)
sk = sk.loc[sorted(sk.index)]
sk = sk.loc[:, sk.sum().sort_values(ascending=False).index]
sk.plot(kind='bar', stacked=True, ax=ax, color=[CAT_PALETTE.get(c, '#ADB5BD') for c in sk.columns],
    edgecolor='white', linewidth=0.3, width=0.7)
ax.set_xlabel('Sample', fontsize=12)
ax.set_ylabel('Number of BGC Regions', fontsize=12)
ax.set_title('BGC Category Stacked Bar Chart by Sample', fontsize=14, fontweight='bold', pad=12)
ax.legend(title='Category', bbox_to_anchor=(1.01, 1), loc='upper left', framealpha=0.9, fontsize=8)
plt.setp(ax.xaxis.get_majorticklabels(), rotation=45, ha='right', fontsize=8)
ax.grid(axis='y', alpha=0.3)
plt.tight_layout()
fig.savefig(os.path.join(OUT, 'bgc_stacked_bar.png'), dpi=150, bbox_inches='tight')
plt.close(fig)
print('4/5 bgc_stacked_bar.png')

# 5. Length histogram
fig, ax = plt.subplots(figsize=(12, 6))
ln = df['region_length_bp']
ax.hist(ln, bins=40, color='#457B9D', alpha=0.7, edgecolor='white')
ax.axvline(ln.median(), color='#E63946', linestyle='--', linewidth=2, label=f'Median: {ln.median():,.0f} bp')
ax.axvline(10000, color='#F4A261', linestyle=':', linewidth=2, label='Large threshold: 10,000 bp')
ax.set_xlabel('Region Length (bp)', fontsize=12)
ax.set_ylabel('Frequency', fontsize=12)
ax.set_title('BGC Region Length Distribution', fontsize=14, fontweight='bold', pad=12)
ax.legend(fontsize=10)
ax.grid(axis='y', alpha=0.3)
ax.set_xlim(0, ln.quantile(0.98))
plt.tight_layout()
fig.savefig(os.path.join(OUT, 'bgc_length_histogram.png'), dpi=150, bbox_inches='tight')
plt.close(fig)
print('5/5 bgc_length_histogram.png')
print('ALL DONE!')
