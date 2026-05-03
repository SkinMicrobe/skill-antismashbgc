#!/usr/bin/env python3
"""
Generate mock antiSMASH .region*.gbk files for testing the antismash-bgc skill.
Mirrors the real antiSMASH 8 output structure:
  - Only .region*.gbk files are produced (NOT final.contigs.gbk)
  - Each region file = one BGC
  - Naming: {scaffold}.region{NN}.gbk
"""
import random
from pathlib import Path

CATEGORIES = {
    "t1pks": "PKS", "transatpks": "PKS", "t3pks": "PKS",
    "nrps": "NRPS", "nrps-like": "NRPS",
    "terpene": "Terpene", "terpene-precursor": "Terpene",
    "bacteriocin": "RiPP", "lasso peptide": "RiPP", "ripp": "RiPP",
    "lanthipeptide-class-i": "RiPP", "lanthipeptide-class-v": "RiPP",
    "siderophore": "Siderophore", "ni-siderophore": "Siderophore",
    "indole": "Indole",
    "arylpolyene": "Other", "hserlactone": "Other",
    "ectoine": "Peptide",
}


def generate_region_gbk(scaffold: str, region_num: int, bgc_type: str,
                         start: int, end: int, contig_edge: bool,
                         sample_name: str, output_path: Path):
    """Generate a realistic antiSMASH 8 .region*.gbk file."""
    length = end - start
    edge_str = "True" if contig_edge else "False"
    category = CATEGORIES.get(bgc_type, "Other")

    content = f"""LOCUS       {scaffold}             {length} bp    DNA              UNK 01-JAN-1980
DEFINITION  {scaffold} flag=0 multi=20.9997 len=673075.
ACCESSION   {scaffold}
VERSION     {scaffold}
KEYWORDS    .
SOURCE      .
  ORGANISM  .
            .
COMMENT     ##antiSMASH-Data-START##
            Version     :: 8.0.4
            Run date    :: 2025-10-15 01:46:03
            NOTE :: This is a single region extracted from a larger record!
            Orig. start :: {start}
            Orig. end   :: {end}
            ##antiSMASH-Data-END##
FEATURES             Location/Qualifiers
     region          1..{length}
                     /candidate_cluster_numbers="1"
                     /contig_edge="{edge_str}"
                     /product="{bgc_type}"
                     /region_number="{region_num}"
                     /tool="antismash"
     protocluster    1..{length}
                     /aStool="rule-based-clusters"
                     /category="{category.lower()}"
                     /contig_edge="{edge_str}"
                     /core_location="[{length//4}:{length//2}](+)"
                     /cutoff="20000"
                     /detection_rule="cds(Something)"
                     /neighbourhood="20000"
                     /product="{bgc_type}"
                     /protocluster_number="1"
                     /tool="antismash"
     CDS             889..1143
                     /locus_tag="ctg1_1"
                     /transl_table=11
                     /translation="MTLLGHIAASEEGAGANNNDMNVKIGMPTDATKIAGVSGLRRSYPCRCDVATRCETPHQIVGTAMITDDRHSKIAGLGGYARFI"
     CDS             1605..2231
                     /locus_tag="ctg1_2"
                     /transl_table=11
                     /translation="MKTVVLIGGGYGLGQIRLAYLHAAGFTPTVNVVTDVADFADFADFADFADFADFADFADF"
     CDS             2500..3200
                     /locus_tag="ctg1_3"
                     /transl_table=11
                     /translation="MHGWTLTDAVVVVGHSQVEVATRALIEAGVKTVISVNDRTVEITPVTVEIPVPVTVPEPEPEP"
ORIGIN
"""
    seq = "".join(random.choices("acgt", k=length))
    seq_lines = []
    for i in range(0, len(seq), 60):
        lineno = i + 1
        seq_lines.append(f"{lineno:>9} {seq[i:i+60]}")
    content += "\n".join(seq_lines) + "\n//\n"

    output_path.write_text(content)


def create_test_dataset(output_dir: Path):
    """Create a realistic multi-sample antiSMASH test dataset."""
    # Dataset: (sample, scaffold, region_num, bgc_type, orig_start, orig_end, contig_edge)
    dataset = [
        # Sample A: 5 BGCs
        ("sample_A", "k127_001", 1, "t1pks", 1000, 25000, False),
        ("sample_A", "k127_001", 2, "nrps", 35000, 58000, False),
        ("sample_A", "k127_002", 1, "terpene-precursor", 500, 12000, True),
        ("sample_A", "k127_003", 1, "ni-siderophore", 2000, 8000, False),
        ("sample_A", "k127_004", 1, "arylpolyene", 3000, 15000, True),
        # Sample B: 4 BGCs
        ("sample_B", "k127_101", 1, "nrps-like", 2000, 45000, False),
        ("sample_B", "k127_101", 2, "bacteriocin", 60000, 65000, False),
        ("sample_B", "k127_102", 1, "siderophore", 1000, 8000, True),
        ("sample_B", "k127_103", 1, "t1pks", 3000, 20000, False),
        # Sample C: 3 BGCs
        ("sample_C", "k127_201", 1, "lasso peptide", 500, 4000, False),
        ("sample_C", "k127_201", 2, "indole", 6000, 15000, False),
        ("sample_C", "k127_202", 1, "terpene", 200, 6000, True),
        # Sample D: 2 BGCs
        ("sample_D", "k127_301", 1, "transatpks", 1000, 35000, False),
        ("sample_D", "k127_302", 1, "lanthipeptide-class-i", 200, 5000, False),
        # Sample E: 1 BGC
        ("sample_E", "k127_401", 1, "hserlactone", 100, 2000, True),
    ]

    for sample, scaffold, rnum, bgc_type, orig_start, orig_end, edge in dataset:
        sample_dir = output_dir / sample
        sample_dir.mkdir(parents=True, exist_ok=True)
        gbk_name = f"{scaffold}.region{rnum:03d}.gbk"
        gbk_path = sample_dir / gbk_name
        # Simulate the region file's local coordinates (always 1..length)
        length = orig_end - orig_start
        generate_region_gbk(scaffold, rnum, bgc_type, orig_start, orig_end, edge,
                             sample, gbk_path)

    print(f"Created test dataset at: {output_dir}")
    print(f"  Samples: {len(set(d[0] for d in dataset))}")
    print(f"  Region files: {len(dataset)}")


if __name__ == "__main__":
    test_dir = Path(__file__).parent.parent / "test_data"
    create_test_dataset(test_dir)
