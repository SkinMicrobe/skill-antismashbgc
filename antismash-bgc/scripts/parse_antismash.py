#!/usr/bin/env python3
"""
Core parser for antiSMASH GenBank (.gbk) output files.
Extracts BGC features from .region*.gbk files produced by antiSMASH 6+.

Supports two directory structures:
  - Nested (sample subdirs): sample_dir/sample_A/k127.region001.gbk
  - Flat (single dir):        input_dir/k127.region001.gbk

Each .region*.gbk file represents ONE biosynthetic gene cluster.
"""

import argparse
import re
import sys
from pathlib import Path
from typing import Dict, List, Optional, Tuple

import pandas as pd
from Bio import SeqIO


# Mapping from antiSMASH category/product to standardized category name
CATEGORY_MAP = {
    # NRPS
    "nrps": "NRPS", "nrps-like": "NRPS",
    # Terpene
    "terpene": "Terpene", "terpene-precursor": "Terpene",
    # PKS
    "pks": "PKS", "t1pks": "PKS", "t2pks": "PKS", "t3pks": "PKS",
    "transatpks": "PKS", "pks-like": "PKS",
    # RiPP
    "ripp": "RiPP", "ripp-like": "RiPP",
    "lanthipeptide": "RiPP",
    "lanthipeptide-class-i": "RiPP", "lanthipeptide-class-ii": "RiPP",
    "lanthipeptide-class-iii": "RiPP", "lanthipeptide-class-iv": "RiPP",
    "lanthipeptide-class-v": "RiPP",
    "thiopeptide": "RiPP", "lasso": "RiPP", "bacteriocin": "RiPP",
    "ras-ripp": "RiPP", "rre-containing": "RiPP",
    "azide-containing-RiPP": "RiPP", "azole-containing-RiPP": "RiPP",
    # Siderophore
    "siderophore": "Siderophore", "ni-siderophore": "Siderophore",
    # Peptide
    "glycopeptide": "Peptide", "lipopeptide": "Peptide",
    "ectoine": "Peptide", "opine-like-metallophore": "Peptide",
    # Indole
    "indole": "Indole", "tryptophan": "Indole",
    # Other
    "arylpolyene": "Other", "hserlactone": "Other",
    "cyclic-lactone-autoinducer": "Other",
    "butyrolactone": "Other", "redox-cofactor": "Other",
    "napaa": "Other", "nrp-metallophore": "Other",
    "other": "Other",
}


def infer_category(product: str, category_qualifier: str = "") -> str:
    """
    Infer broad category from BGC product string or antiSMASH category qualifier.
    antiSMASH 8 writes /category directly (e.g., 'NRPS', 'terpene', 'PKS').
    """
    # Prefer the explicit category qualifier from antiSMASH 8+
    if category_qualifier:
        key = category_qualifier.lower()
        if key in CATEGORY_MAP:
            return CATEGORY_MAP[key]
        # Return capitalized qualifier if no mapping
        return category_qualifier.capitalize()

    # Fallback: infer from product string (check progressively)
    p = product.lower()
    if key := CATEGORY_MAP.get(p):
        return key

    # Additional pattern-based inference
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
    """Safely get the first value of a qualifier as string."""
    vals = feature.qualifiers.get(key, [default])
    if isinstance(vals, list):
        return str(vals[0]) if vals else default
    return str(vals)


def get_qualifier_all(feature, key: str) -> List[str]:
    """Get all values of a qualifier as a list of strings."""
    vals = feature.qualifiers.get(key, [])
    if isinstance(vals, list):
        return [str(v) for v in vals]
    return [str(vals)]


def parse_header_orig_coords(gbk_path: str) -> Tuple[Optional[int], Optional[int]]:
    """
    Extract Orig. start / Orig. end from the ##antiSMASH-Data-START## COMMENT block.
    antiSMASH extracts sub-sequences from the full contig, so the BioPython location
    is relative to the extracted file (usually 0-based), while the header carries
    the original coordinates on the full scaffold.
    Returns (orig_start, orig_end) or (None, None) if not found.
    """
    orig_start, orig_end = None, None
    try:
        with open(gbk_path, "r", errors="replace") as fh:
            for line in fh:
                m = re.match(r"\s+Orig\. start\s+::\s+(\d+)", line)
                if m:
                    orig_start = int(m.group(1))
                m = re.match(r"\s+Orig\. end\s+::\s+(\d+)", line)
                if m:
                    orig_end = int(m.group(1))
                if orig_start is not None and orig_end is not None:
                    break
    except Exception:
        pass
    return orig_start, orig_end


def extract_location_parts(location) -> Tuple[int, int, int]:
    """
    Extract start, end from a Bio.SeqFeature location.
    Handles SimpleLocation, CompoundLocation (e.g. join(...)), and complement.
    Note: BioPython location is relative to the extracted file, NOT the original
    scaffold. Use parse_header_orig_coords() to get the real coordinates.
    """
    try:
        start = int(location.start)
        end = int(location.end)
    except (TypeError, ValueError):
        start, end = 0, 0
    return start, end, end - start


def parse_gbk_file(gbk_path: str, sample_name: str, contig_name: str) -> List[Dict]:
    """
    Parse a single .region*.gbk file and extract the BGC record.
    Each region file represents exactly ONE BGC. We prefer the 'region' feature
    as it has the full cluster extent, but also extract 'protocluster' for core details.

    Coordinates: uses Orig. start/end from ##antiSMASH-Data-START## header (original
    scaffold coordinates) when available, otherwise falls back to BioPython location
    (which is relative to the extracted sub-sequence, usually starting from 0).
    """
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
    scaffold = record.name or "unknown"

    # Extract features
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

    # BGC type: all product values joined
    products = get_qualifier_all(primary, "product")
    bgc_type = products[0] if products else ""

    # Category: prefer explicit qualifier from protocluster, else infer
    category_qualifier = get_qualifier(protocluster_feature, "category", "") if protocluster_feature else ""
    category = infer_category(bgc_type, category_qualifier)

    # Contig edge: "True"/"False" string (capital T in antiSMASH 8)
    contig_edge_raw = get_qualifier(primary, "contig_edge", "False")
    contig_edge = contig_edge_raw in ("True", "true")

    # Coordinates: prefer header values (original scaffold coords), fallback to BioPython location
    orig_start, orig_end = parse_header_orig_coords(gbk_path)
    loc_feature = region_feature or primary
    bp_start, bp_end, bp_length = extract_location_parts(loc_feature.location)

    if orig_start is not None and orig_end is not None:
        start, end = orig_start, orig_end
        coord_source = "header"
    else:
        start, end = bp_start, bp_end
        coord_source = "biopython"

    length = end - start if start is not None and end is not None else 0

    # Core location (from protocluster)
    core_location = get_qualifier(protocluster_feature, "core_location", "") if protocluster_feature else ""

    # Numbers
    region_number = get_qualifier(region_feature, "region_number", "") if region_feature else ""
    cand_numbers = get_qualifier_all(region_feature, "candidate_cluster_numbers") if region_feature else []
    proto_number = get_qualifier(protocluster_feature, "protocluster_number", "") if protocluster_feature else ""

    # Detection
    astool = get_qualifier(primary, "aStool", "") or get_qualifier(primary, "tool", "")
    detection_rule = get_qualifier(protocluster_feature, "detection_rule", "") if protocluster_feature else ""

    # Scaffold name (strip version suffix like .1)
    scaffold_name = record_id.split(".")[0] if record_id else "unknown"

    return [{
        "sample": sample_name,
        "gbk_file": gbk_file,
        "gbk_path": str(gbk_path),
        "record_id": record_id,
        "scaffold": scaffold_name,
        "contig": contig_name,
        "bgc_type": bgc_type,
        "product_all": "; ".join(products),
        "category": category,
        "start": start,
        "end": end,
        "length": length,
        "bp_start": bp_start,
        "bp_end": bp_end,
        "coord_source": coord_source,
        "contig_edge": contig_edge,
        "region_number": region_number,
        "cand_cluster_numbers": "; ".join(cand_numbers),
        "protocluster_number": proto_number,
        "core_location": core_location,
        "aStool": astool,
        "detection_rule": detection_rule,
    }]


def strip_trailing_number_suffix(s: str) -> str:
    """Strip trailing _N (N=digits) suffix from scaffold name.
    e.g. NODE_22_length_..._9.506971_0 -> NODE_22_length_..._9.506971
    antiSMASH adds _0, _1, ... when multiple regions share the same scaffold.
    """
    return re.sub(r"_\d+$", "", s)


def discover_region_gbk_files(input_dir: str) -> List[Tuple[str, str, str, str]]:
    """
    Find all .region*.gbk files under input_dir.
    Supports both nested (sample subdirs) and flat (single-dir) structures.

    Nested example:
      input_dir/sample_A/k127.region001.gbk  -> sample="sample_A", contig="k127"
    Flat example:
      input_dir/k127.region001.gbk            -> sample=input_dir.name, contig="k127"

    Skips final.contigs.gbk and other non-region files.
    Returns list of (absolute_path, sample_name, contig_name, base_scaffold) tuples.
    """
    input_path = Path(input_dir)
    results = []
    all_gbks = sorted(input_path.rglob("*.gbk"))

    # Detect structure: nested if any file is in a subdir of input_dir
    is_nested = any(g.parent != input_path for g in all_gbks)
    parent_name = input_path.name

    for gbk_file in all_gbks:
        if not re.search(r"\.region\d+\.gbk$", gbk_file.name):
            continue
        if is_nested:
            sample_name = gbk_file.parent.name
        else:
            sample_name = parent_name
        # Extract contig name: filename minus .regionNNN.gbk suffix
        contig_raw = re.sub(r"\.region\d+\.gbk$", "", gbk_file.name)
        # For flat dirs, strip leading parent prefix from contig if it starts with it
        if not is_nested and contig_raw.startswith(parent_name):
            contig_clean = contig_raw[len(parent_name):]
        else:
            contig_clean = contig_raw
        base_scaffold = strip_trailing_number_suffix(contig_clean)
        results.append((str(gbk_file), sample_name, contig_clean, base_scaffold))

    return results


def parse_all(input_dir: str, verbose: bool = False, deduplicate: bool = True) -> pd.DataFrame:
    """
    Main entry point: find all .region*.gbk files and parse them.

    Args:
        input_dir: antiSMASH output directory
        verbose: print per-file details
        deduplicate: skip files that are true duplicates (same sample + contig + start
                     coordinates). Different contigs on the same scaffold are distinct
                     genomic regions and are never deduplicated.
    """
    gbk_files = discover_region_gbk_files(input_dir)
    if not gbk_files:
        print(f"[ERROR] No .region*.gbk files found under: {input_dir}", file=sys.stderr)
        print("  Note: antiSMASH region files end with .regionNNN.gbk", file=sys.stderr)
        sys.exit(1)

    all_records = []
    for gbk_path, sample_name, contig_name, base_scaffold in gbk_files:
        records = parse_gbk_file(gbk_path, sample_name, contig_name)
        if records:
            all_records.extend(records)
            if verbose:
                r = records[0]
                print(f"  + {r['sample']}/{r['contig']}: {r['bgc_type']} "
                      f"[{r['start']}-{r['end']}] ({r['length']} bp) edge={r['contig_edge']} "
                      f"({r['coord_source']})")
        else:
            print(f"  [INFO] No BGC features found in: {gbk_path}", file=sys.stderr)

    if not all_records:
        print("[ERROR] No BGC features extracted from any .region*.gbk file.", file=sys.stderr)
        sys.exit(1)

    df = pd.DataFrame(all_records)

    if deduplicate and "base_scaffold" in df.columns:
        before = len(df)
        # Deduplicate: keep shortest contig name per (sample, contig, start) group.
        # Different contigs (e.g. k127_13302 vs k127_5264) are distinct genomic regions
        # and must NOT be deduplicated, even if they share the same base scaffold name
        # and start=0 (which is common for edge-located BGCs).
        seen = {}
        drop_idx = []
        for idx, row in df.iterrows():
            key = (row["sample"], row["contig"], row["start"])
            if key not in seen:
                seen[key] = idx
            else:
                # Prefer shorter contig name (less _N suffix noise)
                if len(str(row["contig"])) < len(str(df.loc[seen[key], "contig"])):
                    drop_idx.append(seen[key])
                    seen[key] = idx
                else:
                    drop_idx.append(idx)
        df = df.drop(index=drop_idx).reset_index(drop=True)
        if drop_idx and verbose:
            print(f"  [DEDUP] Removed {len(drop_idx)} duplicate region file(s)")

    return df


def main():
    parser = argparse.ArgumentParser(description="Parse antiSMASH .region*.gbk files into structured BGC table")
    parser.add_argument("input_dir", help="antiSMASH output directory containing .region*.gbk files")
    parser.add_argument("-o", "--output", default="bgc_summary.csv", help="Output CSV path")
    parser.add_argument("-v", "--verbose", action="store_true", help="Print per-file parsing details")
    parser.add_argument("--no-deduplicate", action="store_true", help="Skip deduplication of _N-suffix region files")
    args = parser.parse_args()

    df = parse_all(args.input_dir, verbose=args.verbose, deduplicate=not args.no_deduplicate)
    df.to_csv(args.output, index=False)
    print(f"[OK] Parsed {len(df)} BGCs from {df['sample'].nunique()} sample(s), "
          f"{df['gbk_file'].nunique()} region file(s). Saved to {args.output}")


if __name__ == "__main__":
    main()
