#!/usr/bin/env python3
"""antiSMASH BGC Analysis"""
import os, re, sys
from pathlib import Path
from Bio import SeqIO
import pandas as pd

INPUT_DIR = "/mnt/cephfs/s2z2/SProject/02-meta/13-metabolism/claude/data/3-antismash"
OUT_DIR   = "/home/com4/.claude/skills/antismash-bgc/workspace/iteration-1/eval-2_with_skill/outputs"
os.makedirs(OUT_DIR, exist_ok=True)

CATEGORY_MAP = {
    "NRPS": "NRPS", "NRPS-like": "NRPS",
    "terpene": "Terpene", "terpene-precursor": "Terpene",
    "PKS": "PKS", "T1PKS": "PKS", "T3PKS": "PKS", "transatpks": "PKS",
    "RiPP": "RiPP", "RiPP-like": "RiPP",
    "lanthipeptide-class-i": "RiPP", "lanthipeptide-class-ii": "RiPP",
    "lanthipeptide-class-iii": "RiPP", "lanthipeptide-class-iv": "RiPP",
    "lanthipeptide-class-v": "RiPP", "lanthipeptide": "RiPP",
    "thiopeptide": "RiPP", "bacteriocin": "RiPP",
    "NI-siderophore": "Siderophore", "siderophore": "Siderophore",
    "glycopeptide": "Peptide", "lipopeptide": "Peptide", "ectoine": "Peptide",
    "indole": "Indole",
}

def infer_category(bgc_type):
    key = bgc_type.strip().lower()
    for k, v in CATEGORY_MAP.items():
        if key == k.lower():
            return v
    return "Other"

print("[1] Discovering .region*.gbk files...", flush=True)
region_files = sorted(Path(INPUT_DIR).rglob("*.region*.gbk"))
print(f"[1] Found {len(region_files)} region files", flush=True)

print("[2] Parsing files...", flush=True)
records = []
skipped = 0

for idx, fpath in enumerate(region_files):
    sample = fpath.parent.name
    fname  = fpath.name
    if idx % 10 == 0:
        print(f"  Parsing {idx+1}/{len(region_files)}: {fname}", flush=True)

    try:
        record = list(SeqIO.parse(str(fpath), "genbank"))[0]
    except Exception as e:
        print(f"  [WARN] Parse error {fname}: {e}", flush=True)
        skipped += 1
        continue

    scaffold = record.id.split(".")[0] if record.id else fname.replace(".gbk","")
    region_feats = [f for f in record.features if f.type == "region"]
    if not region_feats:
        skipped += 1
        continue

    rf = region_feats[0]
    q  = rf.qualifiers
    product_list = q.get("product", [])
    product_all  = "; ".join(product_list)
    bgc_type     = product_list[0] if product_list else "Unknown"
    contig_edge  = q.get("contig_edge", [""])[0] in ("True", "true")

    loc_str = str(rf.location)
    m_start = re.search(r"(\d+):", loc_str)
    m_end   = re.search(r":(\d+)", loc_str)
    sc = int(m_start.group(1)) if m_start else None
    ec = int(m_end.group(1))   if m_end   else None
    length = ec - sc if (sc and ec) else None

    region_number   = q.get("region_number", [""])[0]
    cand_numbers    = q.get("candidate_cluster_numbers", [])
    cand_str        = "; ".join(cand_numbers)

    cds_count = sum(1 for f in record.features if f.type == "CDS")
    gene_names = [f.qualifiers.get("gene",[""])[0] for f in record.features if f.type == "CDS" and f.qualifiers.get("gene",[""])[0]]
    genes_str  = "; ".join(gene_names[:15])

    pf = [f for f in record.features if f.type == "protocluster"]
    if pf:
        dr  = pf[0].qualifiers.get("detection_rule", [""])[0]
        pn  = str(pf[0].qualifiers.get("protocluster_number", [""])[0])
        cl  = str(pf[0].qualifiers.get("core_location", [""])[0])
    else:
        dr, pn, cl = "", "", ""

    orig_s, orig_e = None, None
    for cl2 in q.get("note", []):
        ms2 = re.search(r"Orig\. start :: (\d+)", cl2)
        me2 = re.search(r"Orig\. end :: (\d+)",   cl2)
        if ms2: orig_s = int(ms2.group(1))
        if me2: orig_e = int(me2.group(1))

    records.append({
        "sample": sample, "gbk_file": fname, "gbk_path": str(fpath),
        "record_id": record.id, "scaffold": scaffold,
        "bgc_type": bgc_type, "product_all": product_all,
        "category": infer_category(bgc_type),
        "start": sc, "end": ec, "length": length,
        "contig_edge": contig_edge,
        "region_number": str(region_number).strip(),
        "cand_cluster_numbers": cand_str,
        "protocluster_number": pn,
        "core_location": cl,
        "detection_rule": dr,
        "orig_start": orig_s, "orig_end": orig_e,
        "cds_count": cds_count, "genes": genes_str,
    })

print(f"[2] Parsed {len(records)} BGCs ({skipped} skipped)", flush=True)
df = pd.DataFrame(records)

print(f"\n[3] Global Stats:", flush=True)
print(f"  Total BGCs: {len(df)}", flush=True)
print(f"  Samples: {df['sample'].nunique()}", flush=True)
print(f"  Type counts:", flush=True)
print(df['bgc_type'].value_counts().to_string(), flush=True)
print(f"  Category counts:", flush=True)
print(df['category'].value_counts().to_string(), flush=True)
print(f"  Contig edge: Complete={sum(~df.contig_edge)} Partial={sum(df.contig_edge)}", flush=True)
print(f"  Length: mean={df.length.mean():.0f} median={df.length.median():.0f} max={df.length.max():,} min={df.length.min():,}", flush=True)

print("\n[4] Scoring BGCs...", flush=True)
type_freq = df["bgc_type"].value_counts(normalize=True).to_dict()
max_length = float(df["length"].max()) if df["length"].max() else 1.0

def score_row(r):
    s = 0.0
    s += (0 if r["contig_edge"] else 3)
    if r["length"]:
        s += min(float(r["length"]) / max_length, 1.0) * 4
    freq = type_freq.get(r["bgc_type"], 1.0)
    s += (1 - freq) * 3
    if "pks" in r["bgc_type"].lower() or "nrps" in r["bgc_type"].lower():
        s += 1
    if "hybrid" in r["bgc_type"].lower():
        s += 1
    return round(s, 3)

df["score"] = df.apply(score_row, axis=1)

print("[5] Saving files...", flush=True)
summary_cols = ["sample","gbk_file","scaffold","bgc_type","product_all","category",
                "start","end","length","contig_edge","region_number","cand_cluster_numbers",
                "cds_count","genes","orig_start","orig_end","detection_rule","score"]
df[summary_cols].to_csv(os.path.join(OUT_DIR, "bgc_summary.csv"), index=False)
print(f"  Saved bgc_summary.csv ({len(df)} rows)", flush=True)

top20 = df.sort_values("score", ascending=False).head(20)
top20[summary_cols].to_csv(os.path.join(OUT_DIR, "top_bgc_candidates.csv"), index=False)
print(f"  Saved top_bgc_candidates.csv (top 20)", flush=True)

sample_stats = df.groupby("sample").agg(
    total=("bgc_type","count"),
    complete=("contig_edge", lambda x: (~x).sum()),
    partial=("contig_edge", lambda x: x.sum()),
    types=("bgc_type","nunique"),
    mean_len=("length","mean"),
).round(1)
sample_stats.columns = ["Total_BGC","Complete","Partial","Unique_Types","Mean_Length"]
sample_stats.to_csv(os.path.join(OUT_DIR, "sample_summary.csv"))
print(f"  Saved sample_summary.csv", flush=True)

pivot = pd.crosstab(df["sample"], df["bgc_type"])
pivot.to_csv(os.path.join(OUT_DIR, "sample_bgctype_matrix.csv"))
print(f"  Saved sample_bgctype_matrix.csv", flush=True)

with open(os.path.join(OUT_DIR, "bgc_statistics.txt"), "w") as fh:
    fh.write("antiSMASH BGC Analysis -- Global Statistics\n")
    fh.write("="*60 + "\n\n")
    fh.write(f"Input dir : {INPUT_DIR}\n")
    fh.write(f"Total BGCs: {len(df)}\n")
    fh.write(f"Samples   : {df['sample'].nunique()}\n")
    fh.write(f"BGC Type Distribution:\n{df['bgc_type'].value_counts().to_string()}\n\n")
    fh.write(f"Category Distribution:\n{df['category'].value_counts().to_string()}\n\n")
    fh.write(f"Complete={sum(~df.contig_edge)} Partial={sum(df.contig_edge)}\n\n")
    fh.write(f"Length stats:\n{df['length'].describe().to_string()}\n\n")
    fh.write(f"Per-Sample Summary:\n{sample_stats.to_string()}\n")
print(f"  Saved bgc_statistics.txt", flush=True)

print("\n[6] TOP 20 BGC CANDIDATES:", flush=True)
print(top20[["sample","bgc_type","length","contig_edge","cds_count","score"]].to_string(index=False), flush=True)
print(f"\nAll outputs saved to: {OUT_DIR}", flush=True)
print("Done!", flush=True)