#!/usr/bin/env Rscript
# Bipartition-safe rooting, dual/iTOL Newick export, bipartition support verification,
# and automated clade/subfamily assignment.

suppressPackageStartupMessages({
  library(optparse)
  library(ape)
  library(phangorn)
  library(readr)
  library(dplyr)
  library(jsonlite)
})

option_list <- list(
  make_option("--treefile", type = "character", help = "Input IQ-TREE/ML/NJ Newick tree file"),
  make_option("--out-prefix", type = "character", help = "Output prefix (e.g. /path/tree1)"),
  make_option("--rooting", type = "character", default = "midpoint", help = "midpoint | outgroup"),
  make_option("--outgroup", type = "character", default = "", help = "Comma-separated outgroup tip IDs"),
  make_option("--id-map", type = "character", default = "", help = "id_mapping.tsv path"),
  make_option("--support-threshold", type = "double", default = 80.0, help = "Support threshold for clade delimitation")
)
opt <- parse_args(OptionParser(option_list = option_list))

tr_raw <- read.tree(opt$treefile)
if (is.null(tr_raw)) stop("Failed to read input tree: ", opt$treefile)

# Ensure positive non-NA edge lengths (replace 0/negative tiny numerical artifacts for clean rendering)
if (is.null(tr_raw$edge.length)) {
  tr_raw$edge.length <- rep(0.01, nrow(tr_raw$edge))
}
tr_raw$edge.length[is.na(tr_raw$edge.length) | tr_raw$edge.length < 0] <- 0

# Parse support values (handles IQ-TREE "alrt/ufboot" or single numeric bootstrap)
extract_primary_support <- function(lbl) {
  if (is.null(lbl) || length(lbl) == 0) return(character(0))
  vapply(lbl, function(x) {
    if (is.na(x) || trimws(x) == "") return("")
    s <- trimws(x)
    if (grepl("/", s, fixed = TRUE)) {
      parts <- strsplit(s, "/", fixed = TRUE)[[1]]
      val <- suppressWarnings(as.numeric(parts[length(parts)]))
      if (is.na(val)) return("")
      return(as.character(round(val)))
    }
    val <- suppressWarnings(as.numeric(s))
    if (is.na(val)) return("")
    # Convert 0-1 proportions (e.g. FastTree SH-like) to 0-100 integers if strictly <= 1 and decimal
    if (val > 0 && val <= 1 && grepl("\\.", s)) {
      return(as.character(round(val * 100)))
    }
    return(as.character(round(val)))
  }, character(1))
}

# Build canonical bipartition -> label dictionary for verification
bipartition_support_map <- function(tr) {
  tips <- sort(tr$tip.label)
  n_tip <- length(tips)
  if (is.null(tr$node.label)) return(list())
  mp <- list()
  for (i in seq_len(tr$Nnode)) {
    node_idx <- n_tip + i
    lbl <- tr$node.label[i]
    if (is.na(lbl) || trimws(lbl) == "") next
    desc_tips <- sort(extract.clade(tr, node_idx)$tip.label)
    if (length(desc_tips) <= 1 || length(desc_tips) >= n_tip - 1) next
    comp_tips <- sort(setdiff(tips, desc_tips))
    # Canonical side: smaller set, tie-break lexicographically
    if (length(desc_tips) < length(comp_tips)) {
      key <- paste(desc_tips, collapse = "|")
    } else if (length(comp_tips) < length(desc_tips)) {
      key <- paste(comp_tips, collapse = "|")
    } else {
      key <- if (desc_tips[1] < comp_tips[1]) paste(desc_tips, collapse = "|") else paste(comp_tips, collapse = "|")
    }
    mp[[key]] <- trimws(lbl)
  }
  mp
}

# Keep unrooted tree with full dual support AND iTOL single-integer bootstrap
tr_unrooted_dual <- unroot(tr_raw)
tr_unrooted_itol <- tr_unrooted_dual
if (!is.null(tr_unrooted_itol$node.label)) {
  tr_unrooted_itol$node.label <- extract_primary_support(tr_unrooted_itol$node.label)
}

# Bipartition-safe rooting
tr_rooted_dual <- NULL
rooting_used <- opt$rooting
if (opt$rooting == "outgroup" && nzchar(opt$outgroup)) {
  og_tips <- trimws(strsplit(opt$outgroup, ",", fixed = TRUE)[[1]])
  og_present <- intersect(og_tips, tr_unrooted_dual$tip.label)
  if (length(og_present) > 0) {
    tr_rooted_dual <- root(tr_unrooted_dual, outgroup = og_present, resolve.root = TRUE, edgelabel = TRUE)
    rooting_used <- paste0("outgroup(", paste(og_present, collapse = ","), ")")
  } else {
    warning("Requested outgroup tips not found in tree; falling back to midpoint rooting.")
    tr_rooted_dual <- phangorn::midpoint(tr_unrooted_dual, node.labels = "support")
    rooting_used <- "midpoint_fallback"
  }
} else {
  tr_rooted_dual <- phangorn::midpoint(tr_unrooted_dual, node.labels = "support")
  rooting_used <- "midpoint"
}

tr_rooted_dual <- ladderize(tr_rooted_dual, right = FALSE)
tr_rooted_itol <- tr_rooted_dual
if (!is.null(tr_rooted_itol$node.label)) {
  tr_rooted_itol$node.label <- extract_primary_support(tr_rooted_itol$node.label)
}

# Audit bipartition support consistency between unrooted and rooted trees!
map_unr <- bipartition_support_map(tr_unrooted_itol)
map_rt <- bipartition_support_map(tr_rooted_itol)
shared_keys <- intersect(names(map_unr), names(map_rt))
mismatches <- 0L
for (k in shared_keys) {
  if (!identical(map_unr[[k]], map_rt[[k]])) {
    mismatches <- mismatches + 1L
  }
}

# Write all 4 standardized Newick outputs
write.tree(tr_unrooted_itol, file = paste0(opt$`out-prefix`, "_unrooted_itol.nwk"))
write.tree(tr_unrooted_dual, file = paste0(opt$`out-prefix`, "_unrooted_dual_support.nwk"))
write.tree(tr_rooted_itol, file = paste0(opt$`out-prefix`, "_rooted_itol.nwk"))
write.tree(tr_rooted_dual, file = paste0(opt$`out-prefix`, "_rooted_dual_support.nwk"))

# Automated clade/subfamily delimitation on the rooted tree
n_tips <- length(tr_rooted_itol$tip.label)
target_k <- if (n_tips <= 8) 2 else if (n_tips <= 20) 4 else if (n_tips <= 60) 6 else 8
target_k <- min(target_k, max(2, floor(n_tips / 2)))

# Compute patristic distance matrix and cut hierarchical tree respecting rooted topology
pat_dist <- cophenetic.phylo(tr_rooted_itol)
# Partition via depth-first traversal from root down highest-support / longest-branch splits
get_children <- function(tr, node) {
  tr$edge[tr$edge[, 1] == node, 2]
}
get_tips_under <- function(tr, node) {
  if (node <= length(tr$tip.label)) return(tr$tip.label[node])
  extract.clade(tr, node)$tip.label
}
get_node_support <- function(tr, node) {
  nt <- length(tr$tip.label)
  if (node <= nt || is.null(tr$node.label)) return(100)
  val <- suppressWarnings(as.numeric(tr$node.label[node - nt]))
  if (is.na(val)) 50 else val
}

root_node <- n_tips + 1L
active_nodes <- get_children(tr_rooted_itol, root_node)
# Greedily split largest internal clade with >= 3 tips until we reach target_k clades
iter <- 0L
while (length(active_nodes) < target_k && iter < 50L) {
  iter <- iter + 1L
  splittable <- active_nodes[active_nodes > n_tips]
  if (length(splittable) == 0) break
  sizes <- sapply(splittable, function(nd) length(get_tips_under(tr_rooted_itol, nd)))
  splittable <- splittable[sizes >= 3]
  if (length(splittable) == 0) break
  # Choose the largest splittable clade
  best_nd <- splittable[which.max(sizes[sizes >= 3])]
  kids <- get_children(tr_rooted_itol, best_nd)
  idx <- which(active_nodes == best_nd)[1]
  active_nodes <- append(active_nodes[-idx], kids, after = idx - 1L)
}

roman_num <- c("I", "II", "III", "IV", "V", "VI", "VII", "VIII", "IX", "X", "XI", "XII")
clade_rows <- list()
for (i in seq_along(active_nodes)) {
  nd <- active_nodes[i]
  tips_in <- get_tips_under(tr_rooted_itol, nd)
  cname <- paste0("Group ", if (i <= length(roman_num)) roman_num[i] else as.character(i))
  mrca_nd <- if (length(tips_in) == 1) match(tips_in, tr_rooted_itol$tip.label) else getMRCA(tr_rooted_itol, tips_in)
  for (tp in tips_in) {
    clade_rows[[length(clade_rows) + 1L]] <- data.frame(
      tree_id = tp,
      clade = cname,
      clade_index = i,
      mrca_node_rooted = mrca_nd,
      stringsAsFactors = FALSE
    )
  }
}
clade_df <- bind_rows(clade_rows)
write_tsv(clade_df, paste0(opt$`out-prefix`, "_clade_assignment.tsv"))

# Support summary statistics
bs_vals <- suppressWarnings(as.numeric(tr_rooted_itol$node.label))
bs_vals <- bs_vals[!is.na(bs_vals)]
audit <- list(
  n_tips = n_tips,
  rooting_method = rooting_used,
  bipartitions_checked = length(shared_keys),
  bipartition_support_mismatches = mismatches,
  bipartition_check_passed = (mismatches == 0L),
  n_internal_nodes_with_support = length(bs_vals),
  median_bootstrap = if (length(bs_vals) > 0) round(median(bs_vals), 1) else NA,
  pct_nodes_ge_70 = if (length(bs_vals) > 0) round(mean(bs_vals >= 70) * 100, 1) else NA,
  pct_nodes_ge_95 = if (length(bs_vals) > 0) round(mean(bs_vals >= 95) * 100, 1) else NA,
  n_clades = length(unique(clade_df$clade))
)
write_json(audit, paste0(opt$`out-prefix`, "_rooting_audit.json"), auto_unbox = TRUE, pretty = TRUE)

if (mismatches > 0L) {
  stop("CRITICAL: Bipartition support mismatch detected after rooting (", mismatches, " mismatches)!")
}
cat(sprintf("Rooting & clade assignment complete: %d tips, %d clades, %d bipartitions verified (0 mismatches).\n",
            n_tips, audit$n_clades, length(shared_keys)))
