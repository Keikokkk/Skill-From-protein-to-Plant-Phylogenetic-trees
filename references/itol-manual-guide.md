# iTOL Manual Beautification Guide (`plant phylogenetic trees` V2.0)

Each tree (`tree1_target_species`, `tree2_query_vs_arabidopsis`, `tree3_combined_species_arabidopsis`) outputs a standalone iTOL v6/v7 bundle in `06_itol_bundles/<tree_name>/`.

## Quick 3-Step Workflow

1. Open [iTOL Upload](https://itol.embl.de/upload.cgi) and upload:
   - `*_rooted_itol.nwk` for Rectangular / Circular rooted trees, **or**
   - `*_unrooted_itol.nwk` for Unrooted radial trees.
   Both files use clean single-integer `0–100` bootstrap values so iTOL natively activates its **Bootstraps** controls.
2. Turn on bootstrap display: **Control Panel → Advanced → Bootstraps / metadata → Display → Text** (set Display range e.g. `50–100`).
3. Drag and drop all annotation `.txt` files from the bundle folder onto the iTOL canvas:
   - `01_itol_labels.txt` — Display labels (`At` symbols & `[Query]` prefix)
   - `02_itol_clade_colors.txt` — Subfamily clade range shading & branch coloring
   - `03_itol_label_styles.txt` — Species label colors & bold crimson Query highlight
   - `04_itol_species_symbols.txt` — Species geometric symbols & Query star
   - `05_itol_colorstrip.txt` — Outer subfamily color ring & legend
   - `06_itol_domains.txt` — Pfam conserved domain architecture ring & legend
4. Export via **Export → SVG / PDF** for journal submission or Illustrator layout.
