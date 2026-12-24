# WSL Environment & Reference Cache Setup (`plant phylogenetic trees`)

## Isolated Conda Environment (`plant_phylo`)

Install once inside WSL2 Ubuntu using `conda-forge` and `bioconda` (`--override-channels` avoids Anaconda default channel ToS prompts):

```bash
source ~/miniconda3/etc/profile.d/conda.sh
conda create -n plant_phylo --override-channels -c conda-forge -c bioconda \
  python=3.11 biopython pandas numpy requests openpyxl pyyaml jinja2 pillow \
  blast hmmer mafft trimal "iqtree>=2.2.6" fasttree fastme gffread miniprot cd-hit seqkit gotree \
  "r-base>=4.3" bioconductor-ggtree bioconductor-ggtreeextra bioconductor-treeio \
  r-ape r-phangorn r-tidytree r-ggplot2 r-ggnewscale r-ggrepel r-aplot r-gggenes \
  r-svglite r-ragg r-rcolorbrewer r-optparse r-dplyr r-tidyr r-readr r-scales r-jsonlite -y
```

## Reference Caches (`~/phylo_cache/`)

Initialize once (takes ~1–3 minutes depending on network speed):

```bash
"$HOME/miniconda3/envs/plant_phylo/bin/python" "<wsl-skill-root>/scripts/pipeline.py" preflight --init-cache
```

Cached assets:
- `~/phylo_cache/arabidopsis/`: Araport11/TAIR10 representative proteome (~27,655 AGI loci, 1 longest protein per gene), TAIR official symbol table (`arabidopsis_symbols.tsv`), and BLASTP database (`arabidopsis_rep`).
- `~/phylo_cache/pfam/`: `Pfam-A.hmm` + `hmmpress` binary indices (`.h3f`, `.h3i`, `.h3m`, `.h3p`).

## Path & Performance Notes

- Convert Windows paths (`D:\data\pep.faa`) to WSL paths (`/mnt/d/data/pep.faa`) and quote paths containing spaces.
- Keep output directories on space-free ASCII paths (default `/mnt/d/phylo_results/<project>`).
