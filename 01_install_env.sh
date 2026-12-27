#!/usr/bin/env bash
# First-time environment installer for macOS / Linux / WSL Ubuntu (CAU Influenza Workbench v1.0)
set -euo pipefail
cd "$(dirname "${BASH_SOURCE[0]}")"

echo "========================================================================"
echo "  CAU Animal Influenza Research Laboratory -- First-Time Installer (v1.0)"
echo "========================================================================"

PY="${PYTHON_EXE:-python3}"
echo "[1/3] Installing Python dependencies via: $PY"
"$PY" -m pip install -r requirements.txt

if command -v Rscript >/dev/null 2>&1; then
  echo "[2/3] Installing R packages (Racmacs, ggtree, ape, ggplot2, svglite)..."
  Rscript install_R_packages.R
else
  echo "[2/3] Rscript not found. Please install R >= 4.3 first (https://cran.r-project.org/)."
fi

echo "[3/3] Installing Bioinfo & 3D CLI Suite (HyPhy 2.5, MAFFT, FastTree, IQ-TREE, MrBayes, PyMOL)..."
if command -v apt-get >/dev/null 2>&1; then
  echo "  Detected Ubuntu/Debian apt-get:"
  sudo apt-get update
  sudo apt-get install -y mafft fasttree iqtree mrbayes muscle clustalo hyphy-pt pymol python3-pil python3-numpy default-jre
elif command -v conda >/dev/null 2>&1; then
  echo "  Detected Conda:"
  conda install -y -c conda-forge -c bioconda mafft fasttree iqtree mrbayes muscle clustalo hyphy pymol-open-source
elif command -v brew >/dev/null 2>&1; then
  echo "  Detected Homebrew (macOS):"
  brew install mafft fasttree iqtree2 hyphy pymol || true
  echo "  Tip: For MrBayes / MUSCLE / ClustalO on macOS, Conda bioconda is recommended:"
  echo "    conda install -y -c conda-forge -c bioconda mafft fasttree iqtree mrbayes muscle clustalo hyphy pymol-open-source"
else
  echo "  Please install the following tools via apt or conda:"
  echo "    Ubuntu/WSL: sudo apt-get update && sudo apt-get install -y mafft fasttree iqtree mrbayes muscle clustalo hyphy-pt pymol python3-pil python3-numpy default-jre"
  echo "    Conda     : conda install -y -c conda-forge -c bioconda mafft fasttree iqtree mrbayes muscle clustalo hyphy pymol-open-source"
fi

echo ""
echo "Done! Run ./02_start_workbench.sh to start the local workbench."
