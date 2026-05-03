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
