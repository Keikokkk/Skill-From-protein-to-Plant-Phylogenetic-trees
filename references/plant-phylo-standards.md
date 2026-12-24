# Plant Phylogenetics Standards & Gate Criteria (`plant phylogenetic trees` V2.0)

## 1. Dual-Evidence Family Identification & *Arabidopsis* Literature Benchmarking

- **Why dual evidence + literature benchmarking**: Single-query BLASTP often misses divergent plant subfamilies (false negatives) while pulling in unrelated proteins sharing promiscuous domains (false positives). In *Arabidopsis thaliana*, nearly every major plant gene family has a curated, peer-reviewed genome-wide inventory; cross-checking our automated predictions against published literature guarantees maximum accuracy while remaining transparent about newly annotated or divergent loci.
- **Standard workflow**:
  1. Scan Query with `hmmscan` against `Pfam-A.hmm` (`--cut_ga`, fallback `E <= 1e-3`).
  2. **Online *Arabidopsis* literature lookup**: Search PubMed/PMC/TAIR/PlantTFDB for peer-reviewed papers reporting the *Arabidopsis* family member count and AGI locus IDs (`ATxGxxxxx`). Save structured benchmark JSON (`02_family_id/arabidopsis_literature_benchmark.json`).
  3. Identify *Arabidopsis thaliana* family via Query BLASTP + Pfam `hmmsearch` (supporting `/` Pfam clan OR-groups like `PF01061/PF19055`), verified by `hmmscan` (default model coverage `>= 60%`).
  4. **Benchmark reconciliation (`--at-benchmark-policy literature`, default)**: Compare Skill predictions (`S_skill`) against the published list (`S_lit`), export `02_family_id/arabidopsis_benchmark_comparison.tsv/.xlsx`, adopt `S_lit` (all Araport11 coding loci) as the authoritative *Arabidopsis* baseline for target-species seeding and Trees 2 & 3, and report all `Concordant`, `Literature_Only`, and `Skill_Only` proteins explicitly in `report.md` and `report.html`.
  5. Identify target species full family via Query BLASTP + **all adopted Arabidopsis baseline members as multi-query BLASTP seeds** + Pfam `hmmsearch`, verified by `hmmscan`.
  6. Collapse alternative splice isoforms to 1 longest representative protein per gene locus before searching.
  7. Log every filtered hit in `02_family_id/excluded_candidates.tsv` with explicit exclusion reasons; never discard silently.

## 2. Tree Inference & Bipartition-Safe Rooting

- **Independent alignments**: Tree 1, Tree 2, and Tree 3 are aligned and trimmed independently (`MAFFT L-INS-i` for `<= 200` taxa, `--auto` above; `trimAl -automated1` with automatic relaxation to `-gt 0.3` if `< 30` sites remain).
- **IQ-TREE 2 ModelFinder**: Candidate models explicitly include the plant-specific empirical amino-acid matrix **`Q.plant`** (Minh et al., 2021) alongside `JTT`, `LG`, `WAG`, `VT` and `+I/+G4/+F/+R` rate heterogeneity.
- **Dual support**: `1,000` UFBoot2 (`-bnni`) + `1,000` SH-aLRT replicates. Published reliability benchmark: `SH-aLRT >= 80%` and `UFBoot >= 95%`.
- **Rooted + Unrooted**: Both topologies are preserved and rendered. Midpoint/outgroup rooting uses `phangorn::midpoint(..., node.labels = "support")` / `ape::root(..., edgelabel = TRUE)` followed by an automated bipartition-to-support hash check verifying **0 support shifts**.

## 3. Visualization Standards

- **Rooted layout & uniform clade blocks**: `<= 20` taxa -> Rectangular phylogram; `> 20` taxa -> Circular/Fan phylogram (`18°` open wedge). Every clade background block uses a `geom_rect` layer spanning identical inner (`x = 0`) and outer (`bg_end`) boundaries across all clades (forming uniform concentric pie sectors on circular trees and flush full-width ribbons on rectangular trees).
- **Unrooted layout**: Clean branch-colored Daylight (`<= 120` taxa) or Equal-Angle (`> 120` taxa) radial phylogram without sector background polygons.
- **Branch-midpoint bootstrap labels**: Explicitly displayed at the exact midpoint of each supported branch (`x_mid = (x_parent + x) / 2`; unrooted `y_mid = (y_parent + y) / 2`) with font opacity `alpha = 0.70` (default threshold `>= 50`, configurable via `--bs-min` and `--bs-alpha`).
- **Tree 1 composite**: Always pairs rooted rectangular Tree 1 with Pfam conserved domains (+ Exon-Intron gene structure with CDS/UTR/introns whenever `--target-gff` is supplied or auto-discovered as a sibling GFF/GTF), aligned strictly by exact numeric tip `y_pos`.
