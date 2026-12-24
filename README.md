# Plant Phylogenetic Trees (`plant-phylogenetic-trees` V2.0)

An end-to-end, publication-grade Antigravity Agent Skill for **plant gene family member identification**, **literature-benchmarked *Arabidopsis thaliana* validation**, **3-tree comparative phylogenetic reconstruction (Rooted + Unrooted)**, **publication-ready `ggtree` beautification**, and **iTOL v6/v7 manual refinement bundles**.

---

## Core Capabilities

Given **(1) a single plant protein sequence or NCBI/UniProt/AGI accession** and **(2) a target plant species proteome FASTA** (optionally with `.gff`/`.gff3`/`.gtf`, or genome DNA FASTA fallback):

1. **Plant-Aware Input Preparation & Isoform Deduplication (Stage 1)**
   - Automatically fetches NCBI (`XP_`/`NP_`), UniProt, or TAIR AGI queries and scans conserved domains against local `Pfam-A.hmm`.
   - Collapses alternative splice isoforms to 1 longest representative protein per gene locus (supports GFF3/GTF mapping, NGDC-GWH `Gene=`/`Protein_Accession`, Ensembl/Phytozome headers, heuristic suffix rules, and CD-HIT fallback).
   - Auto-discovers sibling `.gff`/`.gff3`/`.gtf` annotations next to the proteome FASTA for Exon-Intron gene structure visualization.
2. **Dual-Evidence Identification + *Arabidopsis* Literature Benchmarking (Stage 2)**
   - Runs **Query BLASTP + *Arabidopsis* multi-query BLASTP + Pfam HMMER (`hmmsearch`) + full Pfam-A `hmmscan` domain verification** (supports `/` Pfam clan OR-rules such as `PF01061/PF19055` for complete plant ABCG subfamilies).
   - Automatically cross-validates *Arabidopsis* predictions against published peer-reviewed literature benchmarks (`--at-benchmark`), adopts the published *Arabidopsis* inventory as the downstream baseline (`--at-benchmark-policy literature`), and reports every `Concordant`, `Literature_Only`, and `Skill_Only` protein in `arabidopsis_benchmark_comparison.xlsx/.tsv` and the final report.
   - Outputs structured member tables (`.xlsx`/`.tsv` with MW, pI, GRAVY, instability index, Pfam coordinates, and best *Arabidopsis* ortholog), transparent `excluded_candidates.tsv`, and 5 standardized FASTA datasets.
3. **3 Independent Phylogenetic Trees — Rooted & Unrooted (Stage 3)**
   - **Tree 1**: Query + Target species family members
   - **Tree 2**: Query + *Arabidopsis thaliana* family members
   - **Tree 3**: Query + Target species + *Arabidopsis* combined comparative tree
   - Each dataset is independently aligned (**MAFFT L-INS-i / `--auto`**), trimmed (**trimAl `-automated1`**), and inferred via **IQ-TREE 2/3 (`-m MFP` including plant-specific `Q.plant` + 1,000 UFBoot2 `-bnni` + 1,000 SH-aLRT)** (optional `--method nj` or `--method fasttree`).
   - Outputs **both Unrooted and Bipartition-Safe Rooted trees** (midpoint or outgroup rooting) with automated 0-shift bipartition support verification.
4. **Publication-Grade Beautification & iTOL Bundles (Stage 4)**
   - **Rooted trees**: `<= 20` taxa → Rectangular phylogram; `> 20` taxa → Circular/Fan phylogram; all clade pastel blocks share strictly uniform inner (`x = 0`) and outer boundaries.
   - **Unrooted trees**: Clean branch-colored Daylight / Equal-Angle radial phylograms.
   - **Explicit branch-midpoint bootstrap values**: Displayed at the exact midpoint of every supported branch (`>= 50` by default) with `alpha = 0.70` opacity.
   - **Tree 1 Composite Figure**: Always generates an additional pixel-aligned **Rooted Rectangular Tree + Pfam Conserved Domains (+ Exon-Intron Gene Structure when GFF3 is available)** multi-panel figure.
   - **iTOL v6/v7 Drag-and-Drop Bundles**: Exports single-integer bootstrap Newick trees (`*_rooted_itol.nwk` and `*_unrooted_itol.nwk`) plus 6 ready-to-drop annotation files (`LABELS`, `TREE_COLORS`, `DATASET_SYMBOL`, `DATASET_COLORSTRIP`, `DATASET_DOMAINS`) and a Chinese quick-start guide.
   - **Fast Restyle Mode (`pipeline.py restyle`)**: Re-renders figures, iTOL bundles, and reports in seconds without rerunning BLAST, MAFFT, or IQ-TREE.

---

## Quick Setup (Windows + WSL2 Ubuntu)

### 1. Clone into Your Antigravity Skills Directory

```powershell
git clone https://github.com/Keikokkk/Skill-From-protein-to-Plant-Phylogenetic-trees.git "$HOME\.gemini\config\skills\plant-phylogenetic-trees"
```

### 2. Create Isolated WSL Conda Environment (`plant_phylo`)

```bash
bash "/mnt/c/Users/<YOUR_USER>/.gemini/config/skills/plant-phylogenetic-trees/scripts/setup_env.sh"
```

### 3. Initialize One-Time Local Reference Caches (`Araport11/TAIR10` + `Pfam-A.hmm`)

```bash
"$HOME/miniconda3/envs/plant_phylo/bin/python" \
  "/mnt/c/Users/<YOUR_USER>/.gemini/config/skills/plant-phylogenetic-trees/scripts/pipeline.py" \
  preflight --init-cache
```

Uses an 8-worker resumable parallel HTTP Range downloader for `Pfam-A.hmm.gz` and builds local BLASTP / `hmmpress` indices under `~/phylo_cache/`.

---

## Repository Structure

```text
├── SKILL.md                        # Antigravity skill instructions & workflow gates
├── config.yaml                     # Default thresholds, palettes, and cache settings
├── resources/
│   └── environment.yml             # Conda environment specification (plant_phylo)
├── scripts/
│   ├── setup_env.sh                # Resilient 3-phase WSL Conda installer
│   ├── common.py                   # Shared utilities, ProtParam, FASTA/HMMER parsers
│   ├── preflight.py                # Environment verification & parallel cache initializer
│   ├── prepare_inputs.py           # Stage 1: Query resolution, Pfam scan, isoform dedup, GFF3 parser
│   ├── identify_family.py          # Stage 2: Dual-evidence ID + Arabidopsis literature reconciliation
│   ├── build_trees.py              # Stage 3: MAFFT + trimAl + IQ-TREE/NJ/FastTree orchestrator
│   ├── root_and_clade.R            # Bipartition-safe rooting, audit & clade delimitation
│   ├── plot_trees.R                # Stage 4A: ggtree rooted/unrooted + Tree 1 composite plotter
│   ├── export_itol.py              # Stage 4B: iTOL v6/v7 drag-and-drop bundle exporter & validator
│   ├── restyle_trees.R             # Fast figure restyling wrapper
│   ├── build_report.py             # Stage 5: Gate 3 QA & HTML/Markdown report builder
│   └── pipeline.py                 # Unified CLI entrypoint (preflight/prepare/identify/execute/restyle/validate)
└── references/
    ├── environment-wsl.md          # WSL setup & troubleshooting notes
    ├── plant-phylo-standards.md    # Scientific & visualization standards
    └── itol-manual-guide.md        # iTOL manual beautification guide
```

---

## Usage Example

```bash
PY="$HOME/miniconda3/envs/plant_phylo/bin/python"
PIPE="/path/to/plant-phylogenetic-trees/scripts/pipeline.py"

# 1. Prepare Query & Target Proteome (Gate 1)
"$PY" "$PIPE" prepare \
  --run-dir "/mnt/d/phylo_results/my_family" \
  --query-id "XP_057804172.1" \
  --query-name "SmABCG44" \
  --target-proteome "/mnt/e/path/to/species.Protein.faa" \
  --species-name "Salvia miltiorrhiza"

# 2. Identify Members & Reconcile against Published Arabidopsis Benchmark (Gate 2)
"$PY" "$PIPE" identify \
  --run-dir "/mnt/d/phylo_results/my_family" \
  --required-domains "PF01061/PF19055" \
  --at-benchmark "/mnt/d/phylo_results/my_family/02_family_id/arabidopsis_literature_benchmark.json"

# 3. Build 3 Rooted+Unrooted Trees, Render Figures, Export iTOL & Report (Gate 3)
"$PY" "$PIPE" execute --run-dir "/mnt/d/phylo_results/my_family" --confirm

# 4. Optional: Rapid Restyling Without Rebuilding Trees
"$PY" "$PIPE" restyle --run-dir "/mnt/d/phylo_results/my_family" --palette morandi --bs-min 70 --bs-alpha 0.70
```
