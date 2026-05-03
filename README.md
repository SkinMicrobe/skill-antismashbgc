# 🧬 antiSMASH BGC Batch Analysis Skill

[![License: MIT](https://img.shields.io/badge/License-MIT-yellow.svg)](https://opensource.org/licenses/MIT)
[![Python 3.8+](https://img.shields.io/badge/python-3.8+-blue.svg)](https://www.python.org/downloads/)

A powerful toolset and Claude Skill designed for batch parsing, evaluating, and visualizing Biosynthetic Gene Clusters (BGCs) from **antiSMASH (v6+)** output directories. 

This project is tailored for researchers working with multi-omics data, metagenomics, and host-microbe interactions (e.g., skin microbiome analysis), providing an automated pipeline from raw `.region*.gbk` files to publication-ready plots and high-value BGC candidate scoring.

## ✨ Key Features

* **Intelligent Batch Parsing**: Automatically traverses nested or flat antiSMASH output directories, selectively extracting data only from `.region*.gbk` files while ignoring irrelevant contigs.
* **Accurate Coordinate Extraction**: Reconstructs original scaffold coordinates using `##antiSMASH-Data-START##` headers, bypassing BioPython's relative extraction coordinates.
* **Standardized Categorization**: Maps complex BGC products (e.g., *terpene-precursor*, *lanthipeptide*) into standardized high-level categories (NRPS, PKS, RiPP, Terpene, Siderophore, Peptide, Indole, Other).
* **Smart Scoring System**: Automatically computes a composite "High-Value Score" for each BGC based on sequence completeness (contig edges), relative length, rarity within the cohort, and industrial potential (e.g., PKS/NRPS hybrids).
* **Automated Visualization**: Generates global distribution bar charts, BGC category pie charts, and sample-level heatmaps using `matplotlib` and `seaborn`.

## 📂 Project Structure
```text
skill-antismashbgc/
├── evals/                 # Evaluation and benchmarking scripts
├── references/            # antiSMASH GenBank format specifications
├── scripts/
│   ├── parse_antismash.py # Core parser: GBK to structured CSV
│   └── analyze_bgc.py     # Analytics: Scoring, statistics, and plotting
├── test_data/             # Sample datasets for quick testing
├── workspace/             # Default output directory for generated results
└── SKILL.md               # Claude Skill definition and system prompts

⚙️ Installation
Clone the repository and install the required dependencies:

Bash
git clone [https://github.com/SkinMicrobe/skill-antismashbgc.git](https://github.com/SkinMicrobe/skill-antismashbgc.git)
cd skill-antismashbgc

# Install Python dependencies
pip install biopython pandas numpy matplotlib seaborn
🚀 Quick Start
This tool can be used directly via the Command Line Interface (CLI) or integrated as a Claude Skill.

Step 1: Parse antiSMASH Outputs
Extract BGC data into a structured summary table. The input directory can contain multiple sub-folders for different samples.

Bash
python3 scripts/parse_antismash.py /path/to/antismash_output_dir -o workspace/bgc_summary.csv -v
Outputs a 9-column CSV including sample, contig, bgc_type, category, start, end, length, and contig_edge status.



🤖 Using as a Claude Skill
This repository includes a SKILL.md file designed for Claude Desktop integration. When configured, Claude can autonomously trigger this pipeline whenever you provide an antiSMASH output directory and ask questions like:

"Please parse this antiSMASH result folder, summarize the gene cluster distribution, and find the most promising complete NRPS candidates."

⚠️ Notes on antiSMASH 6+ Compatibility
The parser actively targets protocluster features for precise boundaries but falls back to region or cluster features when necessary.

Edge detection relies on the /contig_edge qualifier.

Deduplication logic is built-in to handle trailing _N suffixes generated when multiple regions share the same scaffold.
