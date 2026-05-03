#!/usr/bin/env python3
"""
Extract BGC (Biosynthetic Gene Cluster) candidates from antiSMASH results
and score them for research priority.
"""

import os
import sys
import json
import csv
import glob
import re
from collections import defaultdict

# Try to import Biopython for GBK parsing
try:
    from Bio import SeqIO
    HAS_BIO = True
except ImportError:
    HAS_BIO = False
    print("Warning: Biopython not available, using regex-based GBK parsing")


# ============================================================
# Scoring framework for BGC prioritization
# ============================================================

def score_bgc(bgc_info):
    """
    Calculate a composite priority score for a BGC.
    Higher score = more interesting for research.

    Factors:
    1. BGC length (longer = more genes = more biosynthetic potential) - up to 25 pts
    2. NOT on contig edge (complete clusters better for study) - 15 pts
    3. Type rarity / novelty score - up to 20 pts
    4. Number of genes/CDS in the region - up to 15 pts
    5. Multi-type clusters (hybrid) are more interesting - up to 15 pts
    6. Quality indicator from antiSMASH kind field - 10 pts

    Max score: 100 pts
    """
    score = 0.0
    reasons = []

    # 1. Length score (longer clusters are more complex and potentially more novel)
    length_kb = bgc_info['length_bp'] / 1000.0
    if length_kb >= 50:
        length_score = 25
    elif length_kb >= 30:
        length_score = 20
    elif length_kb >= 20:
        length_score = 15
    elif length_kb >= 10:
        length_score = 10
    elif length_kb >= 5:
        length_score = 7
    else:
        length_score = 4
    score += length_score

    # 2. Contig edge penalty
    if not bgc_info.get('contig_edge', False):
        score += 15
        reasons.append("complete (not on edge)")
    else:
        reasons.append("on contig edge (incomplete)")

    # 3. Type rarity/novelty score
    bgc_type = bgc_info['bgc_type']

    # Rarity weights based on general knowledge:
    # NRPS and PKS are most studied, so slightly lower novelty score
    # Terpenes, RiPPs, NRPS-independent siderophores, PUFA are rarer/more novel
    # Hybrids are always interesting
    type_weights = {
        'nrps': 8, 'pks': 8, 'nrps-like': 6,
        't1pks': 8, 't3pks': 8, 'pks-like': 6,
        'terpene': 14, 'terpenes': 14,
        'ripps': 10, 'bacteriocin': 8, 'lanthipeptide': 10,
        'lasso-peptide': 12, 'head_to_tail': 10,
        'modular-pks': 10, 'transatpks': 9,
        'ni-siderophore': 14, 'nrp-siderophore': 12,
        'pufa': 16,
        'arylpolyene': 10, 'resistance': 5,
        'ectoine': 8, 'melanin': 8,
        'butyrolactone': 8, 'phosphonate': 9,
        'ladderane': 15,
        'indole': 8, 'phenazine': 9,
        't2pks': 8, 't4pks': 8,
        'hglks': 14,
        'blactam': 10, 'siderophore': 12,
        'other': 5, 'unknown': 3
    }

    # Check for hybrid/other type combinations
    all_types = bgc_info.get('all_types', [])
    if len(all_types) > 1:
        type_score = 15  # Hybrid clusters are high value
        reasons.append(f"hybrid cluster ({'+'.join(all_types)})")
    else:
        t = bgc_type.lower().replace('-', '_').replace(' ', '_')
        type_score = 0
        matched = False
        for key, val in type_weights.items():
            if key in t or t in key:
                type_score = val
                matched = True
                break
        if not matched:
            type_score = type_weights.get('other', 5)
        reasons.append(f"type={bgc_type}")

    score += type_score

    # 4. Gene count score
    num_genes = bgc_info.get('num_genes', 0)
    if num_genes >= 30:
        gene_score = 15
    elif num_genes >= 20:
        gene_score = 12
    elif num_genes >= 15:
        gene_score = 9
    elif num_genes >= 10:
        gene_score = 6
    elif num_genes >= 5:
        gene_score = 3
    else:
        gene_score = 1
    score += gene_score

    # 5. Quality from antiSMASH kind field
    kind = bgc_info.get('kind', 'unknown')
    if kind == 'single':
        score += 10
        reasons.append("single-cluster region")
    elif kind == 'hybrid':
        score += 10
        reasons.append("hybrid")
    elif kind == 'neighbouring':
        score += 4
        reasons.append("neighbouring")

    bgc_info['score'] = round(score, 1)
    bgc_info['score_reasons'] = '; '.join(reasons)
    return bgc_info


def parse_gbk_with_biopython(gbk_path):
    """Parse GBK using Biopython."""
    records = list(SeqIO.parse(gbk_path, 'genbank'))
    if not records:
        return []

    record = records[0]
    return parse_gbk_record(record, gbk_path)


def parse_gbk_record(record, gbk_path):
    """Extract BGC info from a parsed GenBank record."""
    results = []

    # Get contig length from definition
    def_line = record.description
    contig_len_match = re.search(r'multi=([\d.]+)\s+len=(\d+)', def_line)
    contig_length = int(contig_len_match.group(2)) if contig_len_match else 0

    # Get original region coordinates from comment
    orig_start = None
    orig_end = None
    for note in record.annotations.get('comment', '').split('\n'):
        m = re.match(r'\s+Orig\.\s+start\s+::\s+(\d+)', note)
        if m:
            orig_start = int(m.group(1))
        m = re.match(r'\s+Orig\.\s+end\s+::\s+(\d+)', note)
        if m:
            orig_end = int(m.group(1))

    region_length = len(record)

    # Count CDS genes
    num_genes = sum(1 for f in record.features if f.type == 'CDS')

    # Find all BGCs (cand_cluster features)
    for feat in record.features:
        if feat.type == 'cand_cluster':
            location_str = str(feat.location)

            # Extract location
            loc_match = re.match(r'\[?(\d+):(\d+)\]?', location_str)
            if loc_match:
                start = int(loc_match.group(1))
                end = int(loc_match.group(2))
            else:
                start = 1
                end = region_length

            # Extract products/types
            products = []
            for val in feat.qualifiers.get('product', []):
                for p in val.split(','):
                    p = p.strip().strip('"')
                    if p:
                        products.append(p)

            bgc_type = products[0] if products else 'unknown'
            all_types = list(set(products))

            # Contig edge
            contig_edge = feat.qualifiers.get('contig_edge', ['False'])[0]
            contig_edge = contig_edge.lower() == 'true'

            # Kind
            kind = feat.qualifiers.get('kind', ['unknown'])[0]

            bgc = {
                'sample': '',
                'contig': record.id,
                'region_file': os.path.basename(gbk_path),
                'region_number': 0,
                'bgc_type': bgc_type,
                'all_types': all_types,
                'length_bp': end - start,
                'location_start': start,
                'location_end': end,
                'contig_length': contig_length,
                'contig_edge': contig_edge,
                'kind': kind,
                'num_genes': num_genes,
                'score': 0,
                'score_reasons': '',
                'orig_start': orig_start,
                'orig_end': orig_end,
            }
            results.append(bgc)

    return results


def parse_gbk_regex(gbk_path):
    """Parse GBK file using regex when Biopython is not available."""
    results = []

    with open(gbk_path, 'r') as f:
        content = f.read()

    # Extract record ID
    id_match = re.search(r'^LOCUS\s+(\S+)', content, re.MULTILINE)
    contig_id = id_match.group(1) if id_match else 'unknown'

    # Extract definition line (contains contig length info)
    def_match = re.search(r'^DEFINITION\s+(.+?)$', content, re.MULTILINE)
    def_line = def_match.group(1) if def_match else ''
    contig_len_match = re.search(r'multi=([\d.]+)\s+len=(\d+)', def_line)
    contig_length = int(contig_len_match.group(2)) if contig_len_match else 0

    # Extract original coordinates
    orig_start_match = re.search(r'Orig\.\s+start\s+::\s+(\d+)', content)
    orig_end_match = re.search(r'Orig\.\s+end\s+::\s+(\d+)', content)
    orig_start = int(orig_start_match.group(1)) if orig_start_match else None
    orig_end = int(orig_end_match.group(1)) if orig_end_match else None

    # Find the region feature (contains products and contig_edge info)
    region_products = []
    region_edge = False
    region_feat_match = re.search(
        r'^\s+region\s+([\d.]+(?::[\d.]+)?(?:\.\.[\d.]+)?)\s*\n(.*?)(?=^\s+\w+\s|\Z)',
        content, re.MULTILINE | re.DOTALL
    )

    # Count CDS features
    num_genes = len(re.findall(r'^\s+CDS\s+', content, re.MULTILINE))

    # Find all cand_cluster features
    # Split by "     cand_cluster" and parse each
    cc_blocks = re.split(r'\n     cand_cluster', '\n' + content)
    # First block is header, skip it
    for block in cc_blocks[1:]:
        block = '     cand_cluster' + block

        # Extract location
        loc_match = re.search(r'^\s+\[?(\d+):(\d+)\]?', block, re.MULTILINE)
        if loc_match:
            start = int(loc_match.group(1))
            end = int(loc_match.group(2))
        else:
            start = 1
            end = orig_end - orig_start if orig_start and orig_end else 0

        # Extract products
        products = []
        prod_matches = re.findall(r'/product="([^"]+)"', block)
        for p in prod_matches:
            for item in p.split(','):
                item = item.strip()
                if item:
                    products.append(item)

        bgc_type = products[0] if products else 'unknown'
        all_types = list(set(products))

        # Extract contig_edge
        edge_match = re.search(r'/contig_edge="(True|False)"', block)
        contig_edge = edge_match.group(1).lower() == 'true' if edge_match else False

        # Extract kind
        kind_match = re.search(r'/kind="([^"]+)"', block)
        kind = kind_match.group(1) if kind_match else 'unknown'

        bgc = {
            'sample': '',
            'contig': contig_id,
            'region_file': os.path.basename(gbk_path),
            'region_number': 0,
            'bgc_type': bgc_type,
            'all_types': all_types,
            'length_bp': end - start,
            'location_start': start,
            'location_end': end,
            'contig_length': contig_length,
            'contig_edge': contig_edge,
            'kind': kind,
            'num_genes': num_genes,
            'score': 0,
            'score_reasons': '',
            'orig_start': orig_start,
            'orig_end': orig_end,
        }
        results.append(bgc)

    return results


def parse_gbk(gbk_path):
    """Parse a GBK file, using Biopython if available."""
    if HAS_BIO:
        return parse_gbk_with_biopython(gbk_path)
    else:
        return parse_gbk_regex(gbk_path)


def main():
    base_dir = '/mnt/cephfs/s2z2/SProject/02-meta/13-metabolism/claude/data/3-antismash'
    output_dir = '/home/com4/.claude/skills/antismash-bgc/workspace/iteration-1/eval-2_without_skill/outputs'

    os.makedirs(output_dir, exist_ok=True)

    # Find all sample directories
    sample_dirs = sorted([d for d in os.listdir(base_dir) if os.path.isdir(os.path.join(base_dir, d))])
    print(f"Found {len(sample_dirs)} sample directories")

    all_bgcs = []

    for sample in sample_dirs:
        sample_path = os.path.join(base_dir, sample)

        # Find all region GBK files
        gbk_files = sorted(glob.glob(os.path.join(sample_path, '*.region*.gbk')))

        for gbk_file in gbk_files:
            bgcs = parse_gbk(gbk_file)
            for bgc in bgcs:
                bgc['sample'] = sample
                scored_bgc = score_bgc(bgc)
                all_bgcs.append(scored_bgc)

    print(f"Total BGCs extracted: {len(all_bgcs)}")

    # Count by type
    type_counts = defaultdict(int)
    for bgc in all_bgcs:
        for t in bgc.get('all_types', [bgc['bgc_type']]):
            type_counts[t] += 1

    print("\nBGC type distribution:")
    for t, c in sorted(type_counts.items(), key=lambda x: -x[1]):
        print(f"  {t}: {c}")

    # Sort by score (descending)
    all_bgcs.sort(key=lambda x: -x['score'])

    # Output 1: top 20 candidates
    top20 = all_bgcs[:20]

    top20_path = os.path.join(output_dir, 'top_bgc_candidates.csv')
    fieldnames = ['rank', 'sample', 'contig', 'region_file', 'bgc_type', 'all_types',
                  'length_bp', 'contig_edge', 'num_genes', 'contig_length', 'kind',
                  'score', 'score_reasons', 'location_start', 'location_end']

    with open(top20_path, 'w', newline='') as f:
        writer = csv.DictWriter(f, fieldnames=fieldnames, extrasaction='ignore')
        writer.writeheader()
        for rank, bgc in enumerate(top20, 1):
            bgc['rank'] = rank
            bgc['all_types'] = '+'.join(bgc['all_types']) if bgc['all_types'] else bgc['bgc_type']
            bgc['length_bp'] = f"{bgc['length_bp']:,}"
            writer.writerow(bgc)

    print(f"\nTop 20 candidates saved to: {top20_path}")

    # Output 2: full summary
    summary_path = os.path.join(output_dir, 'bgc_summary.csv')
    all_fieldnames = ['rank', 'sample', 'contig', 'region_file', 'bgc_type', 'all_types',
                      'length_bp', 'contig_edge', 'num_genes', 'contig_length', 'kind',
                      'score', 'score_reasons', 'location_start', 'location_end']

    with open(summary_path, 'w', newline='') as f:
        writer = csv.DictWriter(f, fieldnames=all_fieldnames, extrasaction='ignore')
        writer.writeheader()
        for rank, bgc in enumerate(all_bgcs, 1):
            bgc['rank'] = rank
            bgc['all_types'] = '+'.join(bgc['all_types']) if bgc['all_types'] else bgc['bgc_type']
            bgc['length_bp'] = f"{bgc['length_bp']:,}"
            writer.writerow(bgc)

    print(f"Full summary ({len(all_bgcs)} BGCs) saved to: {summary_path}")

    # Print top 20 summary
    print("\n" + "="*120)
    print("TOP 20 BGC CANDIDATES FOR PRIORITY RESEARCH")
    print("="*120)
    for rank, bgc in enumerate(top20, 1):
        types_str = '+'.join(bgc['all_types']) if bgc['all_types'] else bgc['bgc_type']
        edge_str = "EDGE" if bgc['contig_edge'] else "COMPLETE"
        print(f"\n#{rank} | Score: {bgc['score']:.1f} | Sample: {bgc['sample']}")
        print(f"    Type: {types_str} | Length: {bgc['length_bp']} bp | Contig edge: {edge_str}")
        print(f"    Genes: {bgc['num_genes']} | Kind: {bgc['kind']} | Score reasons: {bgc['score_reasons']}")
        print(f"    Contig: {bgc['contig']} | Region file: {bgc['region_file']}")


if __name__ == '__main__':
    main()
