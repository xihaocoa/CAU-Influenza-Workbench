<div align="center">

# CAU Influenza Workbench

**A Local Bilingual (English / 中文) Interactive Analysis Platform for Influenza Molecular Evolution, Selection Pressure, 3D Structural Mapping, and Antigenic Cartography**

*Animal Influenza Research Laboratory · College of Veterinary Medicine · China Agricultural University*

[![License: MIT](https://img.shields.io/badge/License-MIT-006c66.svg)](LICENSE)
[![Python 3.10+](https://img.shields.io/badge/Python-3.10%2B-3776ab.svg)](requirements.txt)
[![R 4.3+](https://img.shields.io/badge/R-Racmacs%20%7C%20ggtree-276dc3.svg)](install_R_packages.R)
[![HyPhy 2.5](https://img.shields.io/badge/Selection-HyPhy%202.5-b91c1c.svg)](#2-codon-selection-pressure-hyphy-25--fast-screening)
[![UI: Bilingual](https://img.shields.io/badge/UI-English%20%7C%20%E4%B8%AD%E6%96%87-006c66.svg)](#bilingual-interface-english--中文)

**[English](README.md)** · **[简体中文](README_ZH.md)**

</div>

---

## Overview

**CAU Influenza Workbench** integrates the complete wet-lab-to-publication bioinformatics workflow for influenza A viruses (H5, H3, H9, H1, H7, and custom proteins) into a single, minimalist, **100% local web workbench**—no cloud uploads, no queue times, and zero data leakage.

Designed with a clean scientific interface inspired by the Max Planck Institute Bioinformatics Toolkit and MAFFT, it provides **one-click switching between English (`EN`) and Chinese (`中文`)** right in the top header and bundles **100% synthetic & public-PDB (`2FK0`) demo datasets** so anyone can explore every module immediately after installation.

| Interactive Phylogenetics (English UI) | Multi-Method HyPhy Selection Pressure |
| :---: | :---: |
| ![Phylogenetics English UI](docs/screenshots/01_phylo_en.png) | ![Selection Pressure](docs/screenshots/02_selection_en.png) |
| **Variation & Sequence Logo (Chinese UI)** | **3D HA Structure (`2FK0`) & Racmacs Antigenic Map** |
| ![Variation Chinese UI](docs/screenshots/03_variation_zh.png) | ![Antigenic & Structure](docs/screenshots/04_antigenic_en.png) |

---

## Core Modules

### 1. Phylogenetics, Molecular Clock Dating & Built-in R (`ggtree`) Workspace
- **Multi-method alignment & inference**: MAFFT (`--auto`, `L-INS-i`, `FFT-NS-2`), MUSCLE, Clustal Omega → FastTree 2, IQ-TREE 2 (ModelFinder + UFBoot), MrBayes 3.2 (with NEXUS script export), and pure-Python NJ/UPGMA.
- **Interactive SVG tree canvas**: Rectangular, Fan/Circular, and Time-Scaled layouts; click internal nodes to reroot or select clades; outgroup, midpoint, and best-fit Root-to-Tip (RTT) rooting; custom clade coloring & vector SVG / 300 DPI PNG / rooted Newick export.
- **Molecular clock dating**: Strict & Relaxed Least-Squares Dating (LSD), TreeTime Strict/Relaxed ML clocks with 90% CI bars, TempEst-style Root-to-Tip regression, plus a tip-date audit modal and custom CSV/TSV date override.
- **Built-in R (`ggtree`) sandbox**: Paste custom or AI-generated `ggtree` scripts with auto-injected `TREE_FILE`, `META_FILE`, `OUT_PNG`, `OUT_SVG`, and `OUT_PDF`.

### 2. BEAST 1 & BEAST 2 Downstream Analyzer *(Zero Java Required)*
- Parses TreeAnnotator **MCC trees** (BEAST 1.10 / X & BEAST 2.6 / 2.7) and `.log` / Tracer Skyline `.tsv` files natively in Python.
- Renders publication-grade **MCC time trees with 95% HPD node bars**, branch discrete-trait/rate coloring, exact pairwise `tMRCA` queries, **Lemey GLM Bayes Factor / PIP forest plots**, **Bayesian Skygrid/Skyline `Ne·τ` dynamics**, posterior density & ESS `< 200` diagnostics, and **BSSVS migration heatmaps**.

### 3. Codon Selection Pressure (`dN/dS`) — Official HyPhy 2.5 + Fast Screening
- **Official local HyPhy 2.5 multi-method engine** (Datamonkey-equivalent algorithms running multi-threaded locally): **MEME** (episodic), **FUBAR** (Bayesian), **FEL** (ML LRT), **SLAC** (ancestral counting), **BUSTED** (gene-wide), and **aBSREL** (branch-site).
- Multi-method consensus site barplot & cross-validation table, raw Datamonkey-compatible `.json` & summary `.csv` downloads.
- **Fast tree-free screening** (2–3 s) for rapid sliding-window `ω` profiles and temporal `ω` trajectories.
- **Direct 3D structure link**: Export detected sites to `.csv` or send them to the 3D Crystal Structure module in one click.

### 4. Multi-Subtype Variation Table, Sequence Logo & Shannon Entropy
- Preconfigured mature numbering & antigenic regions for **H5 (Sites A–E)**, **H3 (Wiley A–E)**, **H9 (Site I/II + A–E)**, **H1 (Caton Sa/Sb/Ca1/Ca2/Cb)**, **H7 (A–E)**, and **Custom** proteins with automatic signal-peptide offset detection.
- Interactive **Epitope Comparison Table** (exportable as styled `.xlsx` & vector `.svg`), **WebLogo** (frequency or Bits scaling), and full-length **Shannon Entropy Heatmap**.
- Extract single-strain variants (`A136B`), table mutations, or hypervariable hotspots → save `.csv` or map onto 3D crystal structure with one click.

### 5. 3D Crystal Structure (`2FK0` Trimer) & Physicochemical Simulator
- **Zero-lag interactive 3D preview** using residue-indexed projection (handles `>50,000`-atom biological trimers smoothly).
- **Publication-grade PyMOL molecular surface rendering** with non-overlapping horizontal callout labels (SVG + 300 DPI PNG) and live drag-to-rotate re-rendering.
- **Drag-and-drop site file import** (`.csv / .tsv / .json / .txt`) + one-click cross-module linking from Variation & Selection tabs.
- **Single & multi-site `A → B` physicochemical simulator**: Henderson–Hasselbalch net charge (`Δq`), theoretical `pI`, Kyte–Doolittle hydropathy (`ΔKD`), side-chain volume/area/mass, Grantham chemical distance, BLOSUM62, 3D spatial exposure, charged neighbors within `10 Å`, and N-linked glycosylation (`N-X-S/T`) gain/loss prediction.

### 6. Antigenic Cartography (2D & 3D Racmacs)
- Auto-parses cross-HI tables (`.csv / .tsv / .xlsx`), detects antigen rows, reference sera columns, metadata columns, and left-censored titers (`<80`, `<40`).
- Runs **Smith et al. (2004) / R `Racmacs`** 2D & 3D MDS optimization + 1D–4D dimension tests.
- Interactive **2D SVG map with mouse-draggable strain labels**, customizable **2 AU drift circles**, **live-rotating 3D antigenic space** with vertical drop-lines, and synchronized publication 3D SVG/PNG rendering.

### 7. Built-in Environment Manager & Citation Generator
- Auto-detects local Python, R, WSL/Linux/macOS bioinformatics CLI tools, workspace output explorer with one-click `.zip` export, and a **Citation / Methods Generator** producing BibTeX (`.bib`), EndNote/Zotero (`.ris`), and ready-to-paste *Materials & Methods* text.

---

## Bilingual Interface (English / 中文)

Click the **`中文 | EN`** toggle in the top-right header bar at any time to switch the entire interface—including navigation, inspectors, modals, tables, dynamic cards, SVG titles/legends, tooltips, and toast messages—without reloading or losing your current analysis state. You can also launch directly in English via `http://127.0.0.1:8050/?lang=en`.

---

## Quick Start

### 1. Clone the Repository
```bash
git clone https://github.com/xihaocoa/CAU-Influenza-Workbench.git
cd CAU-Influenza-Workbench
```

### 2. Install Dependencies

#### Windows (Python + R + WSL Ubuntu)
1. Double-click **`01_Install_Environment.bat`** (installs Python packages via `pip`, R packages `Racmacs` & `ggtree`, and guides WSL Ubuntu setup).
2. If you haven't enabled WSL yet, run once in an Administrator PowerShell and reboot:
   ```powershell
   wsl --install -d Ubuntu-22.04
   ```
3. Inside Ubuntu WSL, install the full bioinformatics & structural CLI suite (including HyPhy 2.5 and PyMOL):
   ```bash
   sudo apt-get update && sudo apt-get install -y mafft fasttree iqtree mrbayes muscle clustalo hyphy-pt pymol python3-pil python3-numpy default-jre
   ```

#### Linux / macOS
```bash
chmod +x 01_install_env.sh 02_start_workbench.sh
./01_install_env.sh
```
Or install CLI tools via Conda (`conda-forge` + `bioconda`):
```bash
conda install -y -c conda-forge -c bioconda mafft fasttree iqtree mrbayes muscle clustalo hyphy pymol-open-source
```

### 3. Launch the Workbench
- **Windows**: Double-click **`02_Start_Workbench.bat`**
- **Linux / macOS**: Run **`./02_start_workbench.sh`** (or `python3 server.py`)

Your browser will open automatically at **`http://127.0.0.1:8050`**.

---

## Built-in Synthetic Demo Data

All bundled demonstration datasets under `data/demo/` and `backend/beast_engine.py` are **100% synthetic** (in-silico evolved coding sequences, simulated phylogeny, synthetic 14 × 8 cross-HI matrix, and synthetic BEAST MCC/GLM/BSSVS/Skygrid logs) combined only with the public RCSB PDB structure **`2FK0`** (*Stevens et al., Science 2006*) and published subtype antigenic-site coordinates (`data/reference/epitopes.json`). No unpublished surveillance sequences or clinical/experimental titers are included in this repository.

---

## Project Structure

```text
CAU-Influenza-Workbench/
├── server.py                        # Local Flask API & static web host
├── config/pipeline_config.json      # Tool paths & default demo configuration
├── backend/
│   ├── phylo_engine.py              # MAFFT/IQ-TREE/FastTree/MrBayes, LSD/TreeTime clocks, R ggtree
│   ├── beast_engine.py              # Zero-Java BEAST 1/2 MCC, GLM, BSSVS & Skygrid parser
│   ├── selection_engine.py          # Official HyPhy 2.5 suite (MEME/FUBAR/FEL/SLAC/BUSTED/aBSREL) + fast screen
│   ├── variation_engine.py          # Multi-subtype variation table, WebLogo & Shannon entropy
│   ├── structure_engine.py          # Zero-atom-limit PDB/mmCIF parser, PyMOL renderer & physicochem simulator
│   ├── pymol_custom_worker.py       # Headless PyMOL ray-tracing worker
│   └── antigenic_engine.py          # Auto HI table parser & Racmacs 2D/3D bridge
├── modules/04_antigenic_cartography/02_antigenic_cartography/
│   └── run_racmacs_2d_3d.R          # Standardized Smith et al. (2004) Racmacs script
├── web/
│   ├── index.html                   # Single-page scientific workbench layout
│   ├── styles.css                   # Clean MPI/MAFFT minimalist theme
│   └── js/                          # app.js, i18n.js (EN/中文), phylo/beast/selection/variation/structure/antigenic
├── data/
│   ├── reference/                   # Public RCSB 2FK0.pdb & published epitopes.json
│   └── demo/                        # 100% synthetic demo FASTA, tree, lineage & HI datasets
├── 01_Install_Environment.bat / 01_install_env.sh
├── 02_Start_Workbench.bat     / 02_start_workbench.sh
├── requirements.txt
├── install_R_packages.R
└── LICENSE
```

---

## Citation

If you use **CAU Influenza Workbench** in your research, please cite this repository together with the underlying open-source bioinformatics algorithms (available inside the workbench via **📖 Cite** with BibTeX / RIS / *Materials & Methods* export):

```bibtex
@misc{CAU_Influenza_Workbench_2026,
  author = {{Animal Influenza Research Laboratory, China Agricultural University}},
  title  = {CAU Influenza Workbench: A Local Bilingual Interactive Analysis Platform for Influenza Phylogenetics, Selection Pressure, 3D Structural Mapping, and Antigenic Cartography},
  year   = {2026},
  url    = {https://github.com/xihaocoa/CAU-Influenza-Workbench},
  note   = {College of Veterinary Medicine, China Agricultural University}
}
```

## License

Released under the [MIT License](LICENSE).
