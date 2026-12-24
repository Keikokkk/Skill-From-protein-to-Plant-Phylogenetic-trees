#!/usr/bin/env Rscript
# Stage 4A: Publication-grade phylogenetic tree beautification with explicit bootstrap values
# Supports:
#   - Rooted trees (<= 20 tips: rectangular; > 20 tips: circular/fan)
#   - Unrooted trees (daylight / equal-angle radial layout)
#   - Tree 1 composite figure: Rooted rectangular tree + Pfam conserved domains (+ Exon-Intron structure if GFF3)

suppressPackageStartupMessages({
  library(optparse)
  library(ape)
  library(treeio)
  library(ggtree)
  library(ggtreeExtra)
  library(tidytree)
  library(ggplot2)
  library(ggnewscale)
  library(ggrepel)
  library(aplot)
  library(gggenes)
  library(dplyr)
  library(tidyr)
  library(readr)
  library(scales)
  library(RColorBrewer)
  library(svglite)
  library(ragg)
  library(jsonlite)
})

option_list <- list(
  make_option("--run-dir", type = "character", help = "Project run directory"),
  make_option("--palette", type = "character", default = "nature", help = "nature | morandi | okabe-ito | pastel"),
  make_option("--rect-max-tips", type = "integer", default = 20L, help = "<= N tips -> rectangular; > N -> circular"),
  make_option("--layout-override", type = "character", default = "auto", help = "auto | rectangular | circular"),
  make_option("--bs-min", type = "double", default = 50.0, help = "Minimum bootstrap value to display numerically"),
  make_option("--bs-alpha", type = "double", default = 0.70, help = "Opacity (alpha) for branch-midpoint bootstrap labels"),
  make_option("--support-metric", type = "character", default = "ufboot", help = "ufboot | both"),
  make_option("--dpi", type = "integer", default = 300L, help = "PNG output DPI"),
  make_option("--only-tree", type = "character", default = "", help = "Optional single tree key to render (e.g. tree1_target_species)"),
  make_option("--only-mode", type = "character", default = "all", help = "all | rooted | unrooted | composite")
)
opt <- parse_args(OptionParser(option_list = option_list))

PALETTES <- list(
  nature = c("#4E79A7", "#59A14F", "#F28E2B", "#B07AA1", "#76B7B2", "#E15759", "#EDC948", "#9C755F", "#FF9DA7", "#BAB0AC"),
  morandi = c("#6B8E9B", "#8DA399", "#C5A880", "#A68BA5", "#7FA6A6", "#C07A72", "#B5B289", "#8E7F76", "#B39398", "#9AA5B1"),
  `okabe-ito` = c("#0072B2", "#009E73", "#E69F00", "#CC79A7", "#56B4E9", "#D55E00", "#F0E442", "#999999", "#332288", "#882255"),
  pastel = c("#7AA6C2", "#88C999", "#F4B886", "#C39BD3", "#85C1E9", "#F1948A", "#F7DC6F", "#BFC9CA", "#D7BDE2", "#A3E4D7")
)

clade_pal <- PALETTES[[opt$palette]]
if (is.null(clade_pal)) clade_pal <- PALETTES$nature

SPECIES_COLORS <- c(
  Target = "#2E86AB",
  Arabidopsis = "#52B788",
  Query = "#E63946",
  Outgroup = "#6C757D"
)
SPECIES_SHAPES <- c(
  Target = 16,      # Filled circle
  Arabidopsis = 17, # Filled triangle
  Query = 8,        # Star / asterisk (paired with 18/star overlay)
  Outgroup = 15
)

run_dir <- normalizePath(opt$`run-dir`, mustWork = TRUE)
fam_dir <- file.path(run_dir, "02_family_id")
trees_dir <- file.path(run_dir, "04_trees")
fig_dir <- file.path(run_dir, "05_figures")
dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)

id_map <- read_tsv(file.path(fam_dir, "id_mapping.tsv"), show_col_types = FALSE) %>%
  mutate(
    is_query = as.logical(is_query),
    species_group = as.character(species_group),
    display_label = as.character(display_label)
  )

domains_path <- file.path(fam_dir, "all_domains.tsv")
domains_df <- if (file.exists(domains_path)) read_tsv(domains_path, show_col_types = FALSE) else tibble()

gene_struct_path <- file.path(run_dir, "01_inputs", "target_gene_structure.tsv")
has_gene_struct <- file.exists(gene_struct_path) && file.info(gene_struct_path)$size > 100
gene_struct_df <- if (has_gene_struct) read_tsv(gene_struct_path, show_col_types = FALSE) else tibble()

query_info <- fromJSON(file.path(run_dir, "01_inputs", "query_info.json"))
sp_name <- if (!is.null(query_info$species_name) && nzchar(query_info$species_name)) query_info$species_name else "Target species"

save_all_formats <- function(plot_obj, base_path, width, height, dpi = 300L) {
  # PNG via ragg (crisp antialiasing & Unicode star support)
  ggsave(
    filename = paste0(base_path, ".png"),
    plot = plot_obj,
    device = ragg::agg_png,
    width = width,
    height = height,
    units = "in",
    dpi = dpi,
    bg = "white",
    limitsize = FALSE
  )
  # SVG via svglite
  ggsave(
    filename = paste0(base_path, ".svg"),
    plot = plot_obj,
    device = svglite::svglite,
    width = width,
    height = height,
    units = "in",
    bg = "white",
    limitsize = FALSE
  )
  # PDF via cairo_pdf (fallback to pdf)
  tryCatch({
    ggsave(
      filename = paste0(base_path, ".pdf"),
      plot = plot_obj,
      device = cairo_pdf,
      width = width,
      height = height,
      units = "in",
      bg = "white",
      limitsize = FALSE
    )
  }, error = function(e) {
    ggsave(
      filename = paste0(base_path, ".pdf"),
      plot = plot_obj,
      device = "pdf",
      width = width,
      height = height,
      units = "in",
      bg = "white",
      limitsize = FALSE
    )
  })
}

# Format node bootstrap text according to threshold and metric
format_bs_label <- function(raw_lbl, min_bs = 50.0, metric = "ufboot") {
  vapply(raw_lbl, function(x) {
    if (is.na(x) || trimws(x) == "") return(NA_character_)
    s <- trimws(x)
    if (grepl("/", s, fixed = TRUE)) {
      parts <- strsplit(s, "/", fixed = TRUE)[[1]]
      v_uf <- suppressWarnings(as.numeric(parts[length(parts)]))
      v_al <- suppressWarnings(as.numeric(parts[1]))
      if (is.na(v_uf) || v_uf < min_bs) return(NA_character_)
      if (metric == "both" && !is.na(v_al)) {
        return(sprintf("%.0f/%.0f", v_al, v_uf))
      }
      return(sprintf("%.0f", v_uf))
    }
    v <- suppressWarnings(as.numeric(s))
    if (is.na(v) || v < min_bs) return(NA_character_)
    sprintf("%.0f", v)
  }, character(1))
}

build_clade_color_map <- function(clades) {
  uc <- unique(clades)
  cols <- rep_len(clade_pal, length(uc))
  names(cols) <- uc
  cols
}

# Attach exact branch-midpoint coordinates (x_mid, y_mid) to p$data for bootstrap placement
add_branch_midpoints <- function(df, is_unrooted = FALSE) {
  px <- df$x[match(df$parent, df$node)]
  py <- df$y[match(df$parent, df$node)]
  df$x_mid <- ifelse(is.na(px) | df$node == df$parent, df$x, (px + df$x) / 2)
  df$y_mid <- if (is_unrooted) {
    ifelse(is.na(py) | df$node == df$parent, df$y, (py + df$y) / 2)
  } else {
    df$y
  }
  df
}

# Compute uniform-inner/uniform-outer clade background rectangles from p$data tip y-positions
build_uniform_clade_bg_df <- function(p_obj, clade_df, clade_colors, x_inner, x_outer) {
  tip_y <- p_obj$data %>%
    filter(isTip) %>%
    select(tree_id = label, y) %>%
    inner_join(clade_df %>% select(tree_id, clade), by = "tree_id")
  tip_y %>%
    group_by(clade) %>%
    summarise(
      ymin = min(y, na.rm = TRUE) - 0.5,
      ymax = max(y, na.rm = TRUE) + 0.5,
      .groups = "drop"
    ) %>%
    mutate(
      xmin = x_inner,
      xmax = x_outer,
      fill_col = unname(clade_colors[clade])
    )
}

# Compute MRCA nodes for clade highlighting / outer clade arc labels on rooted tree
get_clade_hilight_df <- function(tr, clade_df, clade_colors) {
  rows <- list()
  for (cl in unique(clade_df$clade)) {
    tips <- intersect(clade_df$tree_id[clade_df$clade == cl], tr$tip.label)
    if (length(tips) == 0) next
    nd <- if (length(tips) == 1) match(tips, tr$tip.label) else getMRCA(tr, tips)
    if (is.null(nd) || is.na(nd)) next
    rows[[length(rows) + 1L]] <- data.frame(
      node = nd,
      clade = cl,
      fill_col = unname(clade_colors[cl]),
      n_tips = length(tips),
      stringsAsFactors = FALSE
    )
  }
  bind_rows(rows)
}

# -------------------------------------------------------------------------
# 1. ROOTED TREE PLOTTER (<= 20 Rectangular; > 20 Circular/Fan)
# -------------------------------------------------------------------------
plot_rooted_tree <- function(nwk_path, clade_tsv, title_text, out_base) {
  tr <- read.tree(nwk_path)
  n_tips <- length(tr$tip.label)
  clade_df <- read_tsv(clade_tsv, show_col_types = FALSE)
  clade_colors <- build_clade_color_map(clade_df$clade)

  tip_meta <- tibble(label = tr$tip.label) %>%
    left_join(id_map, by = c("label" = "tree_id")) %>%
    left_join(clade_df %>% select(tree_id, clade), by = c("label" = "tree_id")) %>%
    mutate(
      display_label = ifelse(is.na(display_label) | display_label == "", label, display_label),
      species_group = ifelse(is.na(species_group), "Target", species_group),
      species_legend = case_when(
        species_group == "Query" ~ "Query Protein",
        species_group == "Arabidopsis" ~ "Arabidopsis thaliana",
        TRUE ~ sp_name
      ),
      font_face = ifelse(species_group == "Query", "bold", "plain"),
      label_color = ifelse(species_group == "Query", "#C1121F", "#1F2937"),
      clade = ifelse(is.na(clade), "Group I", clade)
    )

  layout_choice <- if (opt$`layout-override` != "auto") {
    opt$`layout-override`
  } else if (n_tips <= opt$`rect-max-tips`) {
    "rectangular"
  } else {
    "circular"
  }

  sp_leg_cols <- setNames(
    c("#2E86AB", "#52B788", "#E63946"),
    c(sp_name, "Arabidopsis thaliana", "Query Protein")
  )
  sp_leg_shapes <- setNames(
    c(16, 17, 8),
    c(sp_name, "Arabidopsis thaliana", "Query Protein")
  )
  sp_leg_sizes_rect <- setNames(
    c(2.5, 2.5, 3.6),
    c(sp_name, "Arabidopsis thaliana", "Query Protein")
  )
  base_circ_sz <- max(1.4, min(2.3, 2.7 - n_tips * 0.008))
  sp_leg_sizes_circ <- setNames(
    c(base_circ_sz, base_circ_sz, 3.2),
    c(sp_name, "Arabidopsis thaliana", "Query Protein")
  )
  sp_lbl_cols <- setNames(
    c("#1F2937", "#1F2937", "#C1121F"),
    c(sp_name, "Arabidopsis thaliana", "Query Protein")
  )

  hilight_df <- get_clade_hilight_df(tr, clade_df, clade_colors)
  max_depth <- max(node.depth.edgelength(tr), na.rm = TRUE)
  if (!is.finite(max_depth) || max_depth <= 0) max_depth <- 1.0
  max_lbl_chars <- max(nchar(tip_meta$display_label), na.rm = TRUE)

  if (layout_choice == "rectangular") {
    p <- ggtree(tr, layout = "rectangular", size = 0.65, color = "#374151") %<+% tip_meta

    # Uniform inner (x=0) and outer (rect_bg_end) clade background bands under tree branches
    rect_bg_end <- max_depth * (1.28 + 0.012 * max_lbl_chars)
    bg_df <- build_uniform_clade_bg_df(p, clade_df, clade_colors, x_inner = 0, x_outer = rect_bg_end)
    bg_layer <- geom_rect(
      data = bg_df,
      aes(xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax),
      fill = bg_df$fill_col,
      alpha = 0.16,
      color = NA,
      inherit.aes = FALSE
    )
    p$layers <- c(list(bg_layer), p$layers)

    # Explicit numeric bootstrap support values centered at the exact midpoint of each branch (alpha = 0.70)
    p$data <- add_branch_midpoints(p$data, is_unrooted = FALSE)
    p$data$bs_txt <- ifelse(!p$data$isTip, format_bs_label(p$data$label, opt$`bs-min`, opt$`support-metric`), NA_character_)
    bs_font_size <- max(2.4, min(3.4, 4.0 - n_tips * 0.04))
    tip_font_size <- max(2.6, min(3.8, 4.4 - n_tips * 0.045))

    p <- p +
      geom_text(
        data = subset(p$data, !isTip & !is.na(bs_txt)),
        aes(x = x_mid, y = y_mid, label = bs_txt),
        hjust = 0.5,
        vjust = -0.28,
        size = bs_font_size,
        color = "#111827",
        alpha = opt$`bs-alpha`,
        fontface = "bold",
        inherit.aes = FALSE,
        na.rm = TRUE
      ) +
      geom_tippoint(
        aes(color = species_legend, shape = species_legend, size = species_legend)
      ) +
      scale_color_manual(name = "Taxon / Role", values = sp_leg_cols, drop = TRUE) +
      scale_shape_manual(name = "Taxon / Role", values = sp_leg_shapes, drop = TRUE) +
      scale_size_manual(name = "Taxon / Role", values = sp_leg_sizes_rect, drop = TRUE) +
      ggnewscale::new_scale_color() +
      geom_tiplab(
        aes(label = display_label, fontface = font_face, color = species_legend),
        size = tip_font_size,
        offset = max_depth * 0.035,
        align = FALSE,
        show.legend = FALSE
      ) +
      scale_color_manual(values = sp_lbl_cols, guide = "none") +
      geom_treescale(x = 0, y = -0.6, width = signif(max_depth * 0.2, 1), fontsize = 3.2, linesize = 0.6) +
      coord_cartesian(clip = "off") +
      xlim(0, max_depth * (1.42 + 0.015 * max_lbl_chars)) +
      labs(
        title = title_text,
        subtitle = sprintf("Rooted Phylogram (n = %d) | Node numbers: Bootstrap >= %d", n_tips, round(opt$`bs-min`))
      ) +
      theme_tree2() +
      theme(
        axis.line.x = element_blank(),
        axis.ticks.x = element_blank(),
        axis.text.x = element_blank(),
        plot.title = element_text(face = "bold", size = 13, hjust = 0, margin = margin(b = 3)),
        plot.subtitle = element_text(size = 9.5, color = "#4B5563", hjust = 0, margin = margin(b = 8)),
        legend.position = "bottom",
        legend.title = element_text(face = "bold", size = 9.5),
        legend.text = element_text(size = 9),
        plot.margin = margin(14, 24, 14, 14)
      )

    # Outer clade bar labels
    clade_offset <- max_depth * (0.30 + 0.013 * max_lbl_chars)
    for (i in seq_len(nrow(hilight_df))) {
      if (hilight_df$n_tips[i] >= 2) {
        p <- p + geom_cladelab(
          node = hilight_df$node[i],
          label = hilight_df$clade[i],
          offset = clade_offset,
          offset.text = max_depth * 0.03,
          barsize = 1.6,
          barcolour = hilight_df$fill_col[i],
          textcolor = "#1F2937",
          fontface = "bold",
          fontsize = 3.4,
          align = TRUE
        )
      }
    }

    w <- max(9.0, min(14.0, 7.5 + max_lbl_chars * 0.14))
    h <- max(6.0, min(18.0, 2.6 + n_tips * 0.34))
    save_all_formats(p, paste0(out_base, "_rooted_rectangular"), w, h, opt$dpi)
    return(list(layout = "rectangular", base = paste0(out_base, "_rooted_rectangular")))
  } else {
    # Circular / Fan layout (> 20 tips)
    p <- ggtree(tr, layout = "fan", open.angle = 18, size = 0.45, color = "#374151") %<+% tip_meta

    # Compute outer clade arc offset cleanly beyond the longest tip label (e.g. [Query] TargetGene (...))
    lbl_span_est <- max_depth * (0.14 + max_lbl_chars * 0.022)
    clade_offset <- max_depth * 0.06 + lbl_span_est
    # Uniform INNER boundary (x = 0, tree center) AND uniform OUTER boundary (circ_bg_end) across ALL groups
    circ_bg_end <- max_depth + clade_offset * 0.94
    bg_df <- build_uniform_clade_bg_df(p, clade_df, clade_colors, x_inner = 0, x_outer = circ_bg_end)
    bg_layer <- geom_rect(
      data = bg_df,
      aes(xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax),
      fill = bg_df$fill_col,
      alpha = 0.16,
      color = NA,
      inherit.aes = FALSE
    )
    p$layers <- c(list(bg_layer), p$layers)

    p$data <- add_branch_midpoints(p$data, is_unrooted = FALSE)
    p$data$bs_txt <- ifelse(!p$data$isTip, format_bs_label(p$data$label, opt$`bs-min`, opt$`support-metric`), NA_character_)
    tip_font_size <- max(1.9, min(3.0, 3.4 - n_tips * 0.011))
    bs_font_size <- max(1.6, min(2.5, 2.9 - n_tips * 0.010))

    # Radially oriented numeric bootstrap labels centered at exact midpoint of each branch (alpha = 0.70)
    p <- p +
      geom_text(
        data = subset(p$data, !isTip & !is.na(bs_txt)),
        aes(x = x_mid, y = y_mid, label = bs_txt, angle = ifelse(angle > 90 & angle < 270, angle + 180, angle)),
        size = bs_font_size,
        color = "#111827",
        alpha = opt$`bs-alpha`,
        fontface = "bold",
        hjust = 0.5,
        vjust = -0.25,
        inherit.aes = FALSE
      ) +
      geom_tippoint(
        aes(color = species_legend, shape = species_legend, size = species_legend)
      ) +
      scale_color_manual(name = "Taxon / Role", values = sp_leg_cols, drop = TRUE) +
      scale_shape_manual(name = "Taxon / Role", values = sp_leg_shapes, drop = TRUE) +
      scale_size_manual(name = "Taxon / Role", values = sp_leg_sizes_circ, drop = TRUE) +
      ggnewscale::new_scale_color() +
      geom_tiplab2(
        aes(label = display_label, fontface = font_face, color = species_legend),
        size = tip_font_size,
        offset = max_depth * 0.04,
        show.legend = FALSE
      ) +
      scale_color_manual(values = sp_lbl_cols, guide = "none")

    # Outer clade bars and labels (placed cleanly outside the longest tip label)
    for (i in seq_len(nrow(hilight_df))) {
      if (hilight_df$n_tips[i] >= 2) {
        p <- p + geom_cladelab(
          node = hilight_df$node[i],
          label = hilight_df$clade[i],
          offset = clade_offset,
          offset.text = max_depth * 0.07,
          barsize = 2.2,
          barcolour = hilight_df$fill_col[i],
          textcolor = "#1F2937",
          fontface = "bold",
          fontsize = max(2.8, min(3.8, 4.0 - n_tips * 0.005)),
          angle = "auto",
          horizontal = FALSE,
          align = TRUE
        )
      }
    }

    p <- p +
      xlim(0, max_depth + clade_offset + max_depth * 0.32) +
      labs(
        title = title_text,
        subtitle = sprintf("Rooted Circular Phylogram (n = %d) | Node numbers: Bootstrap >= %d", n_tips, round(opt$`bs-min`))
      ) +
      theme(
        plot.title = element_text(face = "bold", size = 14, hjust = 0.5, margin = margin(b = 4)),
        plot.subtitle = element_text(size = 10, color = "#4B5563", hjust = 0.5, margin = margin(b = 6)),
        legend.position = "bottom",
        legend.title = element_text(face = "bold", size = 10),
        legend.text = element_text(size = 9.5),
        plot.margin = margin(16, 16, 16, 16)
      )

    side <- max(10.0, min(18.0, 8.5 + sqrt(n_tips) * 0.65))
    save_all_formats(p, paste0(out_base, "_rooted_circular"), side, side + 0.8, opt$dpi)
    return(list(layout = "circular", base = paste0(out_base, "_rooted_circular")))
  }
}

# -------------------------------------------------------------------------
# 2. UNROOTED TREE PLOTTER (Daylight / Equal-Angle + Explicit Bootstrap Values)
# -------------------------------------------------------------------------
plot_unrooted_tree <- function(nwk_path, clade_tsv, title_text, out_base) {
  tr <- read.tree(nwk_path)
  n_tips <- length(tr$tip.label)
  clade_df <- read_tsv(clade_tsv, show_col_types = FALSE)
  clade_colors <- build_clade_color_map(clade_df$clade)

  tip_meta <- tibble(label = tr$tip.label) %>%
    left_join(id_map, by = c("label" = "tree_id")) %>%
    left_join(clade_df %>% select(tree_id, clade), by = c("label" = "tree_id")) %>%
    mutate(
      display_label = ifelse(is.na(display_label) | display_label == "", label, display_label),
      species_group = ifelse(is.na(species_group), "Target", species_group),
      species_legend = case_when(
        species_group == "Query" ~ "Query Protein",
        species_group == "Arabidopsis" ~ "Arabidopsis thaliana",
        TRUE ~ sp_name
      ),
      font_face = ifelse(species_group == "Query", "bold", "plain"),
      clade = ifelse(is.na(clade), "Group I", clade)
    )

  # Group OTUs by clade so unrooted branches are colored by subfamily
  grp_list <- split(tip_meta$label, tip_meta$clade)
  tr_grp <- groupOTU(tr, grp_list, group_name = "clade_branch")

  # Prefer daylight layout for <= 120 tips; equal_angle for very large trees (faster & cleaner)
  unr_layout <- if (n_tips <= 120) "daylight" else "equal_angle"
  p <- tryCatch(
    ggtree(tr_grp, layout = unr_layout, aes(color = clade_branch), size = 0.65) %<+% tip_meta,
    error = function(e) {
      ggtree(tr_grp, layout = "equal_angle", aes(color = clade_branch), size = 0.65) %<+% tip_meta
    }
  )

  branch_cols <- c(clade_colors, `0` = "#6B7280")
  sp_leg_cols <- setNames(
    c("#2E86AB", "#52B788", "#E63946"),
    c(sp_name, "Arabidopsis thaliana", "Query Protein")
  )
  sp_leg_shapes <- setNames(
    c(16, 17, 8),
    c(sp_name, "Arabidopsis thaliana", "Query Protein")
  )

  p$data <- add_branch_midpoints(p$data, is_unrooted = TRUE)
  p$data$bs_txt <- ifelse(!p$data$isTip, format_bs_label(p$data$label, opt$`bs-min`, opt$`support-metric`), NA_character_)
  tip_font_size <- max(1.9, min(3.1, 3.4 - n_tips * 0.012))
  bs_font_size <- max(1.6, min(2.6, 2.9 - n_tips * 0.011))

  x_span <- diff(range(p$data$x, na.rm = TRUE))
  y_span <- diff(range(p$data$y, na.rm = TRUE))
  if (!is.finite(x_span) || x_span == 0) x_span <- 1
  if (!is.finite(y_span) || y_span == 0) y_span <- 1

  base_unr_sz <- max(1.6, min(2.6, 2.9 - n_tips * 0.008))
  sp_leg_sizes_unr <- setNames(
    c(base_unr_sz, base_unr_sz, 3.6),
    c(sp_name, "Arabidopsis thaliana", "Query Protein")
  )

  p <- p +
    scale_color_manual(name = "Subfamily / Clade", values = branch_cols, breaks = names(clade_colors)) +
    ggnewscale::new_scale_color() +
    geom_tippoint(
      aes(color = species_legend, shape = species_legend, size = species_legend)
    ) +
    scale_color_manual(name = "Taxon / Role", values = sp_leg_cols, drop = TRUE) +
    scale_shape_manual(name = "Taxon / Role", values = sp_leg_shapes, drop = TRUE) +
    scale_size_manual(name = "Taxon / Role", values = sp_leg_sizes_unr, drop = TRUE) +
    ggrepel::geom_text_repel(
      data = subset(p$data, isTip),
      aes(x = x, y = y, label = display_label, fontface = font_face,
          color = species_legend),
      size = tip_font_size,
      max.overlaps = Inf,
      force = 2.2,
      force_pull = 0.4,
      segment.size = 0.22,
      segment.alpha = 0.55,
      box.padding = 0.22,
      point.padding = 0.18,
      min.segment.length = 0.15,
      show.legend = FALSE
    ) +
    geom_text(
      data = subset(p$data, !isTip & !is.na(bs_txt)),
      aes(x = x_mid, y = y_mid, label = bs_txt),
      size = bs_font_size,
      color = "#111827",
      alpha = 0.70,
      fontface = "bold",
      hjust = 0.5,
      vjust = -0.25,
      inherit.aes = FALSE
    ) +
    coord_fixed(
      xlim = range(p$data$x, na.rm = TRUE) + c(-0.22, 0.22) * x_span,
      ylim = range(p$data$y, na.rm = TRUE) + c(-0.22, 0.22) * y_span,
      clip = "off"
    ) +
    labs(
      title = paste0(title_text, " (Unrooted)"),
      subtitle = sprintf("Unrooted Radial Phylogram (n = %d) | Node numbers: Bootstrap >= %d", n_tips, round(opt$`bs-min`))
    ) +
    theme(
      plot.title = element_text(face = "bold", size = 13.5, hjust = 0.5, margin = margin(b = 4)),
      plot.subtitle = element_text(size = 9.5, color = "#4B5563", hjust = 0.5, margin = margin(b = 8)),
      legend.position = "bottom",
      legend.box = "vertical",
      legend.title = element_text(face = "bold", size = 9.5),
      legend.text = element_text(size = 9),
      plot.margin = margin(16, 16, 16, 16)
    )

  side <- max(10.5, min(20.0, 9.0 + sqrt(n_tips) * 0.88))
  save_all_formats(p, paste0(out_base, "_unrooted"), side, side + 1.0, opt$dpi)
  return(list(layout = "unrooted", base = paste0(out_base, "_unrooted")))
}

# -------------------------------------------------------------------------
# 3. TREE 1 COMPOSITE: ROOTED RECTANGULAR TREE + PFAM DOMAINS (+ EXON-INTRON)
# -------------------------------------------------------------------------
plot_tree1_composite <- function(nwk_path, clade_tsv, out_base) {
  tr <- read.tree(nwk_path)
  n_tips <- length(tr$tip.label)
  clade_df <- read_tsv(clade_tsv, show_col_types = FALSE)
  clade_colors <- build_clade_color_map(clade_df$clade)

  tip_meta <- tibble(label = tr$tip.label) %>%
    left_join(id_map, by = c("label" = "tree_id")) %>%
    left_join(clade_df %>% select(tree_id, clade), by = c("label" = "tree_id")) %>%
    mutate(
      display_label = ifelse(is.na(display_label) | display_label == "", label, display_label),
      species_group = ifelse(is.na(species_group), "Target", species_group),
      font_face = ifelse(species_group == "Query", "bold", "plain"),
      label_color = ifelse(species_group == "Query", "#C1121F", "#1F2937"),
      length_aa = ifelse(is.na(length_aa), 300, as.numeric(length_aa))
    )

  max_depth <- max(node.depth.edgelength(tr), na.rm = TRUE)
  if (!is.finite(max_depth) || max_depth <= 0) max_depth <- 1.0
  max_lbl_chars <- max(nchar(tip_meta$display_label), na.rm = TRUE)
  tip_font_size <- max(2.2, min(3.4, 3.9 - n_tips * 0.025))
  bs_font_size <- max(2.0, min(3.0, 3.4 - n_tips * 0.02))

  hilight_df <- get_clade_hilight_df(tr, clade_df, clade_colors)
  p_tree <- ggtree(tr, layout = "rectangular", size = 0.6, color = "#374151") %<+% tip_meta
  comp_bg_end <- max_depth * (1.32 + 0.014 * max_lbl_chars)
  comp_bg_df <- build_uniform_clade_bg_df(p_tree, clade_df, clade_colors, x_inner = 0, x_outer = comp_bg_end)
  comp_bg_layer <- geom_rect(
    data = comp_bg_df,
    aes(xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax),
    fill = comp_bg_df$fill_col,
    alpha = 0.16,
    color = NA,
    inherit.aes = FALSE
  )
  p_tree$layers <- c(list(comp_bg_layer), p_tree$layers)
  p_tree$data <- add_branch_midpoints(p_tree$data, is_unrooted = FALSE)
  p_tree$data$bs_txt <- ifelse(!p_tree$data$isTip, format_bs_label(p_tree$data$label, opt$`bs-min`, opt$`support-metric`), NA_character_)
  p_tree <- p_tree +
    geom_text(
      data = subset(p_tree$data, !isTip & !is.na(bs_txt)),
      aes(x = x_mid, y = y_mid, label = bs_txt),
      hjust = 0.5, vjust = -0.25,
      size = bs_font_size, color = "#111827", alpha = opt$`bs-alpha`, fontface = "bold",
      inherit.aes = FALSE, na.rm = TRUE
    ) +
    geom_tippoint(
      aes(color = species_group, shape = species_group, size = species_group),
      show.legend = FALSE
    ) +
    scale_color_manual(values = c(Target = "#2E86AB", Query = "#E63946", Arabidopsis = "#52B788"), guide = "none") +
    scale_shape_manual(values = c(Target = 16, Query = 8, Arabidopsis = 17), guide = "none") +
    scale_size_manual(values = c(Target = 2.0, Query = 3.0, Arabidopsis = 2.0), guide = "none") +
    ggnewscale::new_scale_color() +
    geom_tiplab(
      aes(label = display_label, fontface = font_face, color = species_group),
      size = tip_font_size,
      offset = max_depth * 0.03,
      show.legend = FALSE
    ) +
    scale_color_manual(values = c(Target = "#1F2937", Query = "#C1121F", Arabidopsis = "#1F2937"), guide = "none") +
    xlim(0, max_depth * (1.42 + 0.016 * max_lbl_chars)) +
    scale_y_continuous(limits = c(0.4, n_tips + 0.6), expand = c(0, 0)) +
    ggtitle("Phylogenetic Tree") +
    theme_tree2() +
    theme(
      axis.line.x = element_blank(),
      axis.ticks.x = element_blank(),
      axis.text.x = element_blank(),
      plot.title = element_text(face = "bold", size = 12, hjust = 0.5),
      plot.margin = margin(8, 4, 8, 8)
    )

  # Extract EXACT numeric y-positions (1..n_tips) from p_tree so domain & gene structure tracks align pixel-perfect!
  tip_y_map <- p_tree$data %>%
    filter(isTip) %>%
    select(tree_id = label, y_pos = y)

  # Middle panel: Pfam Conserved Domain Architecture using exact numeric y_pos + geom_rect
  dom_sub <- domains_df %>%
    filter(tree_id %in% tr$tip.label) %>%
    inner_join(tip_y_map, by = "tree_id")
  backbone_df <- tip_meta %>%
    select(tree_id = label, length_aa) %>%
    inner_join(tip_y_map, by = "tree_id")
  max_aa <- max(backbone_df$length_aa, na.rm = TRUE)

  dom_names <- unique(dom_sub$pfam_name)
  dom_pal <- rep_len(c("#2A9D8F", "#E9C46A", "#E76F51", "#457B9D", "#8E7DBE", "#F4A261", "#6D597A", "#52B788", "#D95F02", "#7570B3"), length(dom_names))
  names(dom_pal) <- dom_names

  p_dom <- ggplot() +
    geom_segment(
      data = backbone_df,
      aes(x = 0, xend = length_aa, y = y_pos, yend = y_pos),
      color = "#CBD5E1", linewidth = 1.4, lineend = "round"
    ) +
    {
      if (nrow(dom_sub) > 0) {
        geom_rect(
          data = dom_sub,
          aes(xmin = start, xmax = end, ymin = y_pos - 0.34, ymax = y_pos + 0.34, fill = pfam_name),
          color = "#1F2937", linewidth = 0.22
        )
      }
    } +
    scale_fill_manual(name = "Pfam Domain", values = dom_pal) +
    scale_x_continuous(limits = c(0, max_aa * 1.05), expand = c(0.01, 0)) +
    scale_y_continuous(limits = c(0.4, n_tips + 0.6), expand = c(0, 0)) +
    labs(title = "Conserved Pfam Domains", x = "Protein Length (aa)", y = NULL) +
    theme_minimal(base_size = 10) +
    theme(
      axis.text.y = element_blank(),
      axis.ticks.y = element_blank(),
      panel.grid.major.y = element_blank(),
      panel.grid.minor = element_blank(),
      plot.title = element_text(face = "bold", size = 12, hjust = 0.5),
      legend.position = "bottom",
      legend.title = element_text(face = "bold", size = 9),
      legend.text = element_text(size = 8.5),
      plot.margin = margin(8, 8, 8, 4)
    ) +
    guides(fill = guide_legend(nrow = 2, byrow = TRUE))

  # Optional 3rd panel: Exon-Intron Gene Structure (exact numeric y_pos + geom_rect)
  p_struct <- NULL
  has_struct_panel <- FALSE
  if (has_gene_struct && nrow(gene_struct_df) > 0) {
    tx_lookup <- tip_meta %>% select(tree_id = label, original_id, gene_id)
    matched_struct <- gene_struct_df %>%
      inner_join(tx_lookup, by = c("transcript_id" = "original_id"))
    if (nrow(matched_struct) == 0) {
      matched_struct <- gene_struct_df %>%
        inner_join(tx_lookup, by = "gene_id")
    }
    if (nrow(matched_struct) > 0) {
      has_struct_panel <- TRUE
      struct_norm <- matched_struct %>%
        group_by(tree_id) %>%
        mutate(
          g_min = min(start, na.rm = TRUE),
          g_max = max(end, na.rm = TRUE),
          strand_first = first(strand),
          rel_start = ifelse(strand_first == "-", g_max - end, start - g_min),
          rel_end = ifelse(strand_first == "-", g_max - start, end - g_min),
          gene_len_bp = g_max - g_min + 1,
          feat_cat = case_when(
            tolower(feature_type) == "cds" ~ "CDS",
            grepl("utr", tolower(feature_type)) ~ "UTR",
            TRUE ~ "Exon"
          )
        ) %>%
        ungroup() %>%
        inner_join(tip_y_map, by = "tree_id")

      if (any(struct_norm$feat_cat == "CDS")) {
        struct_plot_df <- struct_norm %>% filter(feat_cat %in% c("CDS", "UTR"))
      } else {
        struct_plot_df <- struct_norm
      }

      gene_spans <- tip_y_map %>%
        left_join(struct_norm %>% distinct(tree_id, gene_len_bp), by = "tree_id") %>%
        mutate(gene_len_bp = ifelse(is.na(gene_len_bp), 0, gene_len_bp))

      max_bp <- max(gene_spans$gene_len_bp, na.rm = TRUE)
      p_struct <- ggplot() +
        geom_segment(
          data = gene_spans %>% filter(gene_len_bp > 0),
          aes(x = 0, xend = gene_len_bp, y = y_pos, yend = y_pos),
          color = "#64748B", linewidth = 0.65
        ) +
        geom_rect(
          data = struct_plot_df %>% filter(feat_cat == "UTR"),
          aes(xmin = rel_start, xmax = rel_end, ymin = y_pos - 0.24, ymax = y_pos + 0.24, fill = feat_cat),
          color = "#334155", linewidth = 0.18
        ) +
        geom_rect(
          data = struct_plot_df %>% filter(feat_cat != "UTR"),
          aes(xmin = rel_start, xmax = rel_end, ymin = y_pos - 0.34, ymax = y_pos + 0.34, fill = feat_cat),
          color = "#1E293B", linewidth = 0.20
        ) +
        scale_fill_manual(name = "Gene Structure", values = c(CDS = "#3B82F6", UTR = "#93C5FD", Exon = "#3B82F6")) +
        scale_x_continuous(limits = c(0, max_bp * 1.05), expand = c(0.01, 0), labels = scales::label_number(scale_cut = scales::cut_short_scale())) +
        scale_y_continuous(limits = c(0.4, n_tips + 0.6), expand = c(0, 0)) +
        labs(title = "Exon-Intron Structure", x = "Genomic Length (bp)", y = NULL) +
        theme_minimal(base_size = 10) +
        theme(
          axis.text.y = element_blank(),
          axis.ticks.y = element_blank(),
          panel.grid.major.y = element_blank(),
          panel.grid.minor = element_blank(),
          plot.title = element_text(face = "bold", size = 12, hjust = 0.5),
          legend.position = "bottom",
          legend.title = element_text(face = "bold", size = 9),
          legend.text = element_text(size = 8.5),
          plot.margin = margin(8, 12, 8, 4)
        )
    }
  }

  # Combine panels side-by-side cleanly with aplot::plot_list (exact y=1..n_tips alignment!)
  if (has_struct_panel && !is.null(p_struct)) {
    composite <- aplot::plot_list(p_tree, p_dom, p_struct, ncol = 3, widths = c(1.15, 1.0, 0.95))
  } else {
    composite <- aplot::plot_list(p_tree, p_dom, ncol = 2, widths = c(1.15, 1.0))
  }

  w <- if (has_struct_panel) 16.5 else 13.0
  h <- max(6.2, min(22.0, 2.8 + n_tips * 0.30))
  out_name <- if (has_struct_panel) paste0(out_base, "_with_domains_and_gene_structure") else paste0(out_base, "_with_domains")
  save_all_formats(composite, out_name, w, h, opt$dpi)
  return(list(composite_base = out_name, has_gene_structure = has_struct_panel))
}

# -------------------------------------------------------------------------
# MAIN EXECUTION ACROSS ALL 3 TREES
# -------------------------------------------------------------------------
tree_specs <- list(
  list(key = "tree1_target_species", title = paste0("Tree 1: Query + ", sp_name, " Family Members"), bonus_composite = TRUE),
  list(key = "tree2_query_vs_arabidopsis", title = "Tree 2: Query + Arabidopsis thaliana Family Members", bonus_composite = FALSE),
  list(key = "tree3_combined_species_arabidopsis", title = paste0("Tree 3: Combined (Query + ", sp_name, " + Arabidopsis)"), bonus_composite = FALSE)
)

manifest_path <- file.path(fig_dir, "figures_manifest.json")
rendered <- if (file.exists(manifest_path) && (nzchar(opt$`only-tree`) || opt$`only-mode` != "all")) {
  fromJSON(manifest_path, simplifyVector = FALSE)
} else {
  list()
}
for (spec in tree_specs) {
  tkey <- spec$key
  if (nzchar(opt$`only-tree`) && tkey != opt$`only-tree`) next
  tdir <- file.path(trees_dir, tkey)
  # Use dual_support Newick if metric == "both", else iTOL single-number Newick
  rt_nwk <- file.path(tdir, paste0(tkey, ifelse(opt$`support-metric` == "both", "_rooted_dual_support.nwk", "_rooted_itol.nwk")))
  un_nwk <- file.path(tdir, paste0(tkey, ifelse(opt$`support-metric` == "both", "_unrooted_dual_support.nwk", "_unrooted_itol.nwk")))
  clade_tsv <- file.path(tdir, paste0(tkey, "_clade_assignment.tsv"))

  if (!file.exists(rt_nwk) || !file.exists(un_nwk)) {
    message("Skipping rendering for ", tkey, " (tree files not found).")
    next
  }

  out_base <- file.path(fig_dir, tkey)
  prev <- if (!is.null(rendered[[tkey]])) rendered[[tkey]] else list()
  res_rt <- prev$rooted
  res_un <- prev$unrooted
  res_comp <- prev$composite

  if (opt$`only-mode` %in% c("all", "rooted")) {
    message("Rendering ", tkey, " (Rooted) ...")
    res_rt <- plot_rooted_tree(rt_nwk, clade_tsv, spec$title, out_base)
  }
  if (opt$`only-mode` %in% c("all", "unrooted")) {
    message("Rendering ", tkey, " (Unrooted) ...")
    res_un <- plot_unrooted_tree(un_nwk, clade_tsv, spec$title, out_base)
  }
  if (isTRUE(spec$bonus_composite) && opt$`only-mode` %in% c("all", "composite")) {
    message("Rendering Tree 1 composite (Tree + Pfam Domains", if (has_gene_struct) " + Gene Structure" else "", ") ...")
    res_comp <- plot_tree1_composite(rt_nwk, clade_tsv, out_base)
  }
  rendered[[tkey]] <- list(rooted = res_rt, unrooted = res_un, composite = res_comp)
}

write_json(rendered, manifest_path, auto_unbox = TRUE, pretty = TRUE)
message("Stage 4A rendering completed successfully.")
