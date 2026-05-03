# antiSMASH 6+ GenBank (.gbk) Format Reference

## Overview

antiSMASH produces standard GenBank-format files that are fully readable by BioPython's `SeqIO`.
Each `.gbk` file contains genomic sequence and feature annotations, including antiSMASH-specific
feature types for biosynthetic gene clusters (BGCs).

## File Structure

A typical antiSMASH `.gbk` file has three sections:

1. **HEADER** — LOCUS, DEFINITION, SOURCE, ORGANISM, REFERENCE lines
2. **FEATURES** — Feature table with annotations (source, CDS, protocluster, cluster, etc.)
3. **ORIGIN** — Genomic sequence in lowercase

## antiSMASH-Specific Feature Types

antiSMASH adds these non-standard feature types to the GenBank feature table:

| Feature Type | antiSMASH Version | Description |
|---|---|---|
| `protocluster` | All versions | Core biosynthetic genes with precise boundaries (primary target) |
| `cluster` | All versions | Full cluster region including flanking genes |
| `cand_cluster` | 6+ only | Candidate cluster combining one or more protoclusters |
| `region` | 6+ | Broader genomic region that may contain multiple BGCs |
| `aSdomain` | All versions | Modular PKS/NRPS domains within CDS features |

## protocluster Feature (Primary Target)

### Location

Standard GenBank location string, e.g.:
- `10234..48765` (contiguous)
- `join(10234..12400, 13500..14800)` (compound/discontinuous)

Both SimpleLocation and CompoundLocation are handled by BioPython.

### Qualifiers

All values are **strings** (no native types).

| Qualifier | Mandatory | Value Format | Example |
|---|---|---|---|
| `/product` | Yes | String | `nrps`, `t1pks`, `terpene`, `nrps-t1pks` |
| `/proto_core_location` | Yes | Location string | `10234..12400` |
| `/cutoff` | Yes | Integer string | `2` |
| `/start` | Yes | Integer string | `-2` |
| `/end` | Yes | Integer string | `2` |
| `/contig_edge` | No | `"true"` or `"false"` | `"false"` |
| `/product_classes` | No | JSON-like list string | `'["NRPS","transAT-PKS"]'` |
| `/cluster_number` | No | Integer string | `1` |
| `/candidate_cluster_number` | No | Integer string | `1` |
| `/tool` | No | String | `antismash` |
| `/detection` | No | String | `default` |
| `/smcogs` | No | String | `SMCOG0001...` |
| `/taxonomy` | No | String | `bacterial` |

### Example protocluster Feature

```
     protocluster        join(10234..12400, 13500..14800)
                     /proto_core_location="10234..12400"
                     /product="nrps"
                     /cutoff=2
                     /start=-2
                     /end=2
                     /contig_edge="false"
                     /product_classes=["NRPS"]
                     /cluster_number=1
                     /candidate_cluster_number=1
```

## cluster Feature (Fallback)

Used when `protocluster` is absent. Broader region including flanking genes.

| Qualifier | Notes |
|---|---|
| `/cluster_type` | May replace `/product` in some files |
| `/product` | Same as protocluster |
| `/contig_edge` | `"true"`/`"false"` string |
| `/cluster_number` | Sequential number |

## cand_cluster Feature (antiSMASH 6+)

Combines multiple protoclusters into a single candidate cluster.

| Qualifier | Notes |
|---|---|
| `/cand_cluster_number` | Sequential candidate number |
| `/product` | Combined product prediction |
| `/product_classes` | Combined list |
| `/contig_edge` | `"true"`/`"false"` string |
| `/proto_cluster_location` | Location of contained protocluster |

## BioPython Parsing

```python
from Bio import SeqIO

for record in SeqIO.parse("output.gbk", "genbank"):
    for feature in record.features:
        if feature.type == "protocluster":
            product = feature.qualifiers["product"][0]       # string
            contig_edge = feature.qualifiers.get("contig_edge", ["false"])[0]
            is_edge = contig_edge.lower() == "true"           # convert to bool
            start = int(feature.location.start)              # works for Simple & Compound
            end = int(feature.location.end)
            product_classes_raw = feature.qualifiers.get("product_classes", [])
            # May need json.loads() on the string
```

## Key Parsing Pitfalls

1. **contig_edge is a string, not bool** — always compare with `.lower() == "true"`
2. **product_classes may be JSON string** — wrap in `json.loads()` for list
3. **Integer qualifiers are strings** — use `int()` conversion
4. **Compound locations** — `int()` works on both SimpleLocation and CompoundLocation .start/.end
5. **Missing qualifiers** — always use `.get(key, [default])` pattern
6. **Some files only have `cluster` features** — fall back when `protocluster` is absent
