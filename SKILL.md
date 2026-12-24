---
name: plant-phylogenetic-trees
description: >-
  Plant phylogenetic trees (V2.0) — End-to-end plant gene family member identification,
  3-tree comparative phylogenetic reconstruction (Rooted + Unrooted with explicit bootstrap
  values), publication-grade ggtree beautification, Tree 1 Pfam domain/gene-structure
  composite figures, and iTOL v6/v7 manual beautification bundles. Activate whenever the user
  provides a plant protein sequence or NCBI/UniProt/AGI accession together with a target plant
  species proteome FASTA (or genome FASTA + GFF3) and wants to identify target-species and
  Arabidopsis thaliana family members and build/beautify intraspecific, Arabidopsis-anchored,
  and combined phylogenetic trees.
---

# plant phylogenetic trees (V2.0)

Run a reproducible, publication-grade plant gene family identification and phylogenetic analysis
workflow inside the isolated WSL Ubuntu Conda environment `plant_phylo` while writing
Windows-accessible deliverables (Excel/TSV member tables, standardized FASTAs, Rooted & Unrooted
Newick trees, PDF/SVG/PNG figures, iTOL v6/v7 drag-and-drop bundles, and `report.html` / `report.md`).

Resolve `<skill-root>` relative to this `SKILL.md`. On WSL, convert Windows paths
(`D:\...` → `/mnt/d/...`, `C:\...` → `/mnt/c/...`) and always quote paths containing spaces.

---

## 1. Required Inputs & Slot Check

Collect from the user before running:
- **Query Plant Protein** (one of):
  - `--query-fasta "<WSL_PATH>"` (local `.faa` / `.fasta`)
  - `--query-seq "<AMINO_ACID_SEQ>"` (raw protein sequence)
  - `--query-id "<ACCESSION>"` (NCBI `XP_`/`NP_`, UniProt ID, or TAIR `ATxGxxxxx`)
  - Optional `--query-name "<LABEL>"`
- **Target Plant Species Genome File**:
  - **Primary (recommended)**: `--target-proteome "<WSL_PATH>"` (protein FASTA `.pep.fa`/`.faa`/`.gz`), optionally with `--target-gff "<WSL_PATH>"` (enables exact gene-locus deduplication + Tree 1 **Exon-Intron Gene Structure** track). **Automatic sibling GFF discovery**: if `--target-gff` is omitted, `prepare_inputs.py` automatically detects a matching `.gff3`/`.gff`/`.gtf` in the same folder as `--target-proteome` so Tree 1 automatically renders the full 3-panel **Tree + Pfam Domains + Exon-Intron Gene Structure** composite!
  - **Fallback**: `--target-genome "<WSL_PATH>"` + `--target-gff "<WSL_PATH>"` (`gffread` translation), or `--target-genome` alone (`TBLASTN + miniprot`).
- **Species Metadata**:
  - `--species-name "<Species Name>"` (e.g. `"Oryza sativa"`, `"Solanum lycopersicum"`)
  - Optional `--species-prefix` (e.g. `Os`, `Sl`, `Gh`) and `--run-dir` (default `/mnt/d/phylo_results/<project_name>`).

Ask the user only when required inputs are missing or ambiguous.

---

## 2. Non-Negotiable Scientific & Engineering Rules

1. **Preflight first**: Run `pipeline.py preflight --json` before any analysis. If caches (`~/phylo_cache/arabidopsis` or `~/phylo_cache/pfam`) are missing, run `pipeline.py preflight --init-cache`.
2. **Two mandatory human-in-the-loop gates**:
   - **Gate 1 (`prepare`)**: Inspect Query Pfam domains, defining domain architecture, and deduplicated target proteome count; confirm family boundaries (or `--domain-policy primary|all`, `--min-domain-counts`, `--mode dual|blast-only`).
   - **Gate 2 (`identify` → wait → `execute --confirm`)**: Present exact confirmed counts (`target_species_confirmed`, `arabidopsis_confirmed`, `excluded_candidates`) and allow the user to inspect `target_species_members.tsv`, `arabidopsis_members.tsv`, and `excluded_candidates.tsv` (and pass `--manual-include` / `--manual-exclude` if desired) **before** running Stage 3 tree inference.
3. **Mandatory Online *Arabidopsis* Literature Benchmark & Dual-Evidence Reconciliation**:
   - **Automatic Literature Search (before Stage 2 `identify`)**: Whenever identifying *Arabidopsis thaliana* homologs, the agent MUST automatically search the web and peer-reviewed literature (`search_web` targeting PubMed/PMC/TAIR/PlantTFDB/genome-wide family inventories) to check whether published papers report the canonical *Arabidopsis* family member **count** and **AGI locus IDs** (`ATxGxxxxx`).
   - **Literature as Authoritative Baseline**: When a verified published *Arabidopsis* AGI list is found, write it with full citation metadata into `<RUN_DIR>/02_family_id/arabidopsis_literature_benchmark.json` and pass `--at-benchmark "<WSL_PATH>"` (default `--at-benchmark-policy literature`) to `pipeline.py identify`. The pipeline ALWAYS runs its own dual-evidence method (**BLASTP + HMMER(Pfam) conserved domain verification**) first, cross-validates `S_skill` vs. `S_literature`, and **adopts the published literature set as the authoritative *Arabidopsis* baseline** for downstream target-species multi-query BLASTP seeding and Trees 2 & 3.
   - **Mandatory Discrepancy Reporting**: Final reports (`report.md`, `report.html`, and `02_family_id/arabidopsis_benchmark_comparison.xlsx/.tsv`) MUST explicitly report the concordance (`Concordant`, Recall/Precision) and every gene-by-gene difference (`Literature_Only` vs. `Skill_Only`) between the Skill's dual-evidence predictions and the published literature inventory, along with biological/annotation explanations.
   - **Dual-evidence identification & Pfam clan OR-rules**: Default is **Query BLASTP + Arabidopsis multi-query BLASTP + Pfam HMMER (`hmmsearch`) + full Pfam-A `hmmscan` verification**. Support shell-safe `/` OR-groups in `--required-domains` (e.g., `PF01061/PF19055` for complete plant ABCG subfamilies, or `PF00069/PF07714` for Pkinase/Pkinase_Tyr RLKs) so sister Pfam domains are recalled cleanly without pan-superfamily false positives. Never silently drop excluded candidates — always write them with explicit reasons to `02_family_id/excluded_candidates.tsv`.
4. **Independent 3-tree inference (Rooted + Unrooted)**:
   - Tree 1 (`tree1_target_species`): Query + target species members.
   - Tree 2 (`tree2_query_vs_arabidopsis`): Query + *Arabidopsis thaliana* members.
   - Tree 3 (`tree3_combined_species_arabidopsis`): Query + target species + *Arabidopsis* members.
   - Align and trim each dataset independently (**MAFFT L-INS-i / `--auto` + trimAl `-automated1`**) and infer via **IQ-TREE 2 (`-m MFP` including `Q.plant` + 1000 UFBoot2 `-bnni` + 1000 SH-aLRT)** (optional `--method nj` or `--method fasttree`).
   - Produce **BOTH Rooted (bipartition-safe midpoint/outgroup rooting with 0-shift verification) AND Unrooted** trees for every dataset.
5. **Publication aesthetics, uniform clade shading & branch-midpoint bootstrap values**:
   - **Rooted layout & uniform inner/outer clade shading**: **≤ 20 tips → Rectangular**, **> 20 tips → Circular/Fan**. On ALL rooted trees (Circular, Rectangular, and Tree 1 composite), EVERY clade's pastel background block MUST share both an **identical inner boundary (`x = 0`, root origin)** and an **identical outer boundary** (concentric flush circle right inside the outer clade arcs on circular trees; flush right edge on rectangular trees) — never ragged per-clade MRCA step edges.
   - **Unrooted layout**: Clean branch-colored **Daylight / Equal-Angle radial phylogram** (no sector background polygons), with colored subfamily branches, species tip shapes, and bold crimson Query ★ highlight.
   - **Explicit branch-midpoint bootstrap values**: Numeric bootstrap values (`≥ 50` by default, configurable via `--bs-min`, `--bs-alpha`, and `--support-metric ufboot|both`) MUST be placed at the **exact midpoint of every supported branch** (`x_mid = (x_parent + x) / 2`, and `y_mid = (y_parent + y) / 2` on unrooted trees) with font opacity **`alpha = 0.70`** (no opaque white label boxes).
   - **Tree 1 composite figure**: Always generate an extra 3-panel composite aligning rooted rectangular Tree 1 (with uniform inner/outer clade bands and branch-midpoint bootstraps) pixel-perfect by numeric tip `y_pos` with **Pfam conserved domains** and **Exon-Intron gene structure** (CDS + UTR + introns, automatically enabled whenever `--target-gff` is supplied or a sibling `.gff`/`.gff3`/`.gtf` is auto-discovered).
6. **iTOL manual beautification compliance**: Export `*_rooted_itol.nwk` and `*_unrooted_itol.nwk` with standard single-integer `0–100` bootstrap values plus the 6 drag-and-drop iTOL v6/v7 annotation files (`01_itol_labels.txt` through `06_itol_domains.txt` + `README_iTOL_guide.txt`) for all 3 trees, validated in Gate 3.

---

## 3. Execution Steps (WSL `plant_phylo`)

Run commands inside WSL using the `plant_phylo` Python executable (replace `<CONDA_ROOT>` with your WSL Conda root, e.g. `$HOME/miniconda3` or `$HOME/miniforge3`):

```powershell
# Step 0: Preflight check (add --init-cache on first run)
wsl -d Ubuntu -- bash -lc '$HOME/miniconda3/envs/plant_phylo/bin/python "<wsl-skill-root>/scripts/pipeline.py" preflight --json'

# Step 1: Prepare inputs & inspect Gate 1
wsl -d Ubuntu -- <CONDA_ROOT>/envs/plant_phylo/bin/python "<wsl-skill-root>/scripts/pipeline.py" prepare `
  --run-dir "<WSL_RUN_DIR>" `
  --query-fasta "<WSL_QUERY_FAA>" `
  --target-proteome "<WSL_TARGET_PEP_FAA>" `
  --species-name "<Species Name>"

# Step 1.5 (Agent): Search peer-reviewed literature / TAIR / PlantTFDB for published Arabidopsis family AGI IDs & count;
# save to "<RUN_DIR>/02_family_id/arabidopsis_literature_benchmark.json" when found.

# Step 2: Identify gene family members, reconcile against published Arabidopsis benchmark, & PAUSE AT GATE 2
wsl -d Ubuntu -- <CONDA_ROOT>/envs/plant_phylo/bin/python "<wsl-skill-root>/scripts/pipeline.py" identify `
  --run-dir "<WSL_RUN_DIR>" `
  --at-benchmark "<WSL_RUN_DIR>/02_family_id/arabidopsis_literature_benchmark.json"

# Step 3: After explicit user approval of Gate 2 member lists, execute Stages 3-5
wsl -d Ubuntu -- <CONDA_ROOT>/envs/plant_phylo/bin/python "<wsl-skill-root>/scripts/pipeline.py" execute `
  --run-dir "<WSL_RUN_DIR>" --confirm

# Optional: Fast 5-10s restyling (after editing clade_assignment.tsv, palette, bs-min, or layout)
wsl -d Ubuntu -- <CONDA_ROOT>/envs/plant_phylo/bin/python "<wsl-skill-root>/scripts/pipeline.py" restyle `
  --run-dir "<WSL_RUN_DIR>" --palette morandi --bs-min 70
```

---

## 4. Completion Report Format

After Gate 3 passes, report concisely in chat:
- Member counts table (Target species confirmed, *Arabidopsis* confirmed, Excluded borderline hits, Query self-match status).
- 3-tree inference summary table (Taxa, MSA raw → trimmed cols, best-fit model, rooting method, median bootstrap, bipartition verification status).
- Exact Windows file paths to:
  - Member tables (`02_family_id/*.xlsx`, `*.tsv`) and FASTA files (`02_family_id/fasta/*.faa`)
  - All Rooted & Unrooted figures (`05_figures/*.png`, `.svg`, `.pdf`) including Tree 1 domain/gene-structure composite
  - iTOL drag-and-drop bundles (`06_itol_bundles/tree1|tree2|tree3/`)
  - Interactive report (`report.html`, `report.md`)

---

## 5. Progressive Reference Docs

Read only when needed:
- [WSL Environment & Cache Setup](./references/environment-wsl.md)
- [Plant Phylogenetics Standards & Gate Criteria](./references/plant-phylo-standards.md)
- [iTOL Manual Beautification Guide](./references/itol-manual-guide.md)
