#!/usr/bin/env bash
set -euo pipefail

export PYTHONUNBUFFERED=1
export CONDA_PLUGINS_USE_SHARDED_REPODATA=false
export CONDA_REMOTE_MAX_RETRIES=10
export CONDA_REMOTE_CONNECT_TIMEOUT_SECS=30
export CONDA_REMOTE_READ_TIMEOUT_SECS=120

source "$HOME/miniconda3/etc/profile.d/conda.sh"

retry_cmd() {
  local max_tries=4
  local n=1
  while true; do
    "$@" && return 0
    if (( n >= max_tries )); then
      echo "Command failed after $max_tries attempts: $*" >&2
      return 1
    fi
    echo "Attempt $n failed; retrying in 5s ..." >&2
    n=$((n + 1))
    sleep 5
  done
}

echo "=== Phase 1: Creating/updating plant_phylo with Python 3.11 & Bioinformatics CLI tools ==="
if [ -d "$HOME/miniconda3/envs/plant_phylo/bin" ]; then
  retry_cmd conda install -n plant_phylo --override-channels -c conda-forge -c bioconda \
    python=3.11 \
    blast hmmer mafft trimal "iqtree>=2.2.6" fasttree fastme \
    gffread miniprot cd-hit seqkit gotree -y
else
  retry_cmd conda create -n plant_phylo --override-channels -c conda-forge -c bioconda \
    python=3.11 \
    blast hmmer mafft trimal "iqtree>=2.2.6" fasttree fastme \
    gffread miniprot cd-hit seqkit gotree -y
fi

echo "=== Phase 2: Installing Python packages ==="
retry_cmd "$HOME/miniconda3/envs/plant_phylo/bin/pip" install --no-input --retries 5 --timeout 60 \
  biopython pandas numpy requests openpyxl pyyaml jinja2 pillow

echo "=== Phase 3: Installing R & ggtree publication visualization stack ==="
retry_cmd conda install -n plant_phylo --override-channels -c conda-forge -c bioconda \
  "r-base>=4.3" \
  bioconductor-ggtree bioconductor-ggtreeextra bioconductor-treeio \
  r-ape r-phangorn r-tidytree r-ggplot2 r-ggnewscale r-ggrepel \
  r-aplot r-gggenes r-svglite r-ragg r-rcolorbrewer r-optparse \
  r-dplyr r-tidyr r-readr r-scales r-jsonlite -y

echo "=== plant_phylo environment installation COMPLETE ==="
