#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(optparse)
  library(rtracklayer)   # import/export BED (gz ok)
  library(GenomicRanges)
  library(IRanges)
  library(GenomeInfoDb)
  library(dplyr)
  library(readr)
  library(igraph)
  library(eulerr)
})

# ------------------- CLI -------------------
opt_list <- list(
  make_option("--setA", type="character", help="Comma-separated BED(s) for Set A"),
  make_option("--setB", type="character", help="Comma-separated BED(s) for Set B"),
  make_option("--setC", type="character", default=NULL, help="(optional) Comma-separated BED(s) for Set C"),
  make_option("--setD", type="character", default=NULL, help="(optional) Comma-separated BED(s) for Set D"),
  make_option("--labels", type="character", default=NULL,
              help="Comma-separated labels for sets (2-4 labels). Default: A,B[,C[,D]]"),
  make_option("--out-prefix", type="character", default="euler_sets",
              help="Output prefix for PNG/TSV/BED [default %default]"),
  make_option("--ignore-strand", action="store_true", default=TRUE,
              help="Ignore strand for overlaps [default %default]")
)
opt <- parse_args(OptionParser(option_list = opt_list), print_help_and_exit = TRUE)

if (is.null(opt$setA) || is.null(opt$setB)) {
  stop("Missing required arguments: --setA and --setB\n", call. = FALSE)
}

# ------------------- helpers -------------------
split_csv <- function(x) unlist(strsplit(x, ",", fixed = TRUE))

# Read any BED-like file and keep ONLY the first 3 columns (chrom, start, end)
# - Works with BED3/4/6/12, narrowPeak/broadPeak, gzipped BED
# - Drops all metadata columns, forces strand="*"
# - Clamps starts to >= 1
read_bed_any <- function(path) {
  # 1) Try fast, typed BED import
  ok <- TRUE
  gr <- tryCatch(
    {
      g <- rtracklayer::import(path, format = "BED")
      # keep only chrom, start, end
      mcols(g) <- NULL
      strand(g) <- "*"
      # clamp starts
      ranges(g) <- IRanges(start = pmax(start(g), 1L), end = end(g))
      sort(g, ignore.strand = TRUE)
    },
    error = function(e) { ok <<- FALSE; e }
  )
  if (ok) return(gr)
  
  # 2) Fallback: robust TSV reader that only uses the first 3 columns.
  # Works with gz; ignores comments; coerces to integer safely.
  suppressWarnings({
    tb <- readr::read_tsv(
      file = path,
      col_names = FALSE,
      col_types = readr::cols(.default = readr::col_character()),
      comment = "#",
      progress = FALSE
    )
  })
  if (ncol(tb) < 3) stop("File has fewer than 3 columns: ", path)
  
  # Coerce start/end to integer (floor if decimals show up)
  chr  <- tb[[1]]
  sraw <- suppressWarnings(as.numeric(tb[[2]]))
  eraw <- suppressWarnings(as.numeric(tb[[3]]))
  if (any(is.na(sraw) | is.na(eraw))) {
    bad <- which(is.na(sraw) | is.na(eraw))[1]
    stop("Non-numeric coordinates in first 3 columns at row ", bad, " in ", path)
  }
  # BED is 0-based, half-open. We preserve as given, but must be integers.
  start_i <- pmax(floor(sraw), 0L)      # allow 0
  end_i   <- pmax(floor(eraw), start_i) # ensure end >= start
  
  GRanges(seqnames = chr,
          ranges   = IRanges(start = as.integer(start_i), end = as.integer(end_i)),
          strand   = "*") |>
    sort(ignore.strand = TRUE)
}

read_summit_set <- function(paths) {
  grl <- lapply(paths, function(p) read_bed_any(p))
  sort(unique(do.call(c, grl)))
}

n_unique_overlaps <- function(X, Y, ignore.strand = TRUE, minbp = 1L) {
  sum(countOverlaps(X, Y, ignore.strand = ignore.strand, minoverlap = minbp) > 0)
}

pairwise_overlap_matrix <- function(sets, ignore.strand = TRUE) {
  n <- length(sets)
  M <- matrix(0L, n, n, dimnames = list(names(sets), names(sets)))
  for (i in seq_len(n)) {
    for (j in seq_len(n)) {
      M[i, j] <- n_unique_overlaps(sets[[i]], sets[[j]], ignore.strand = ignore.strand)
    }
  }
  M
}

# Generate all combination labels like "A&B&C" for provided set names
combination_labels <- function(keys) {
  out <- character(0)
  k <- length(keys)
  for (m in 1:k) {
    cmb <- utils::combn(keys, m, simplify = FALSE)
    out <- c(out, vapply(cmb, function(x) paste(x, collapse = "&"), character(1)))
  }
  out
}

# ------------------- load sets -------------------
sets_in <- list(
  A = split_csv(opt$setA),
  B = split_csv(opt$setB)
)
if (!is.null(opt$setC)) sets_in$C <- split_csv(opt$setC)
if (!is.null(opt$setD)) sets_in$D <- split_csv(opt$setD)

# Labels
default_labels <- names(sets_in)
if (!is.null(opt$labels)) {
  labs <- split_csv(opt$labels)
  if (length(labs) != length(sets_in)) stop("--labels must have the same number as provided sets.")
  names(sets_in) <- default_labels # keep keys A/B/C/D for combinations
  plot_labels <- labs
} else {
  plot_labels <- default_labels
}
names(plot_labels) <- names(sets_in)  # map key->label

# Read inputs (no midpoint conversion, no resizing)
sets_raw <- lapply(sets_in, function(paths) read_summit_set(paths))

# Harmonize seqlevels style across all sets
template <- sets_raw[[1]]
for (i in seq_along(sets_raw)) {
  try(seqlevelsStyle(sets_raw[[i]]) <- seqlevelsStyle(template), silent = TRUE)
}
# Keep only common seqlevels
common <- Reduce(intersect, lapply(sets_raw, seqlevels))
sets_raw <- lapply(sets_raw, keepSeqlevels, value = common, pruning.mode = "coarse")

# ------------------- Connected components (loci) -------------------
ALL <- GRanges()
for (nm in names(sets_raw)) {
  mcols(sets_raw[[nm]])$.__set__ <- nm
  ALL <- c(ALL, sets_raw[[nm]])
}
if (length(ALL) == 0L) stop("No intervals after import/processing.")

hits <- findOverlaps(ALL, drop.self = TRUE, drop.redundant = TRUE,
                     ignore.strand = opt$`ignore-strand`)

if (length(hits) > 0L) {
  edges <- cbind(as.character(queryHits(hits)), as.character(subjectHits(hits)))
  g <- graph_from_edgelist(edges, directed = FALSE)
  memb <- components(g)$membership
  comp <- integer(length(ALL))
  comp[as.integer(names(memb))] <- memb
  missing <- which(comp == 0L)
  if (length(missing)) comp[missing] <- max(memb, 0L) + seq_len(length(missing))
} else {
  comp <- seq_along(ALL)
}

# For each component, list unique present sets (A/B/C/D)
comp_df <- data.frame(comp = comp, set = mcols(ALL)$.__set__, stringsAsFactors = FALSE) |>
  dplyr::group_by(comp) |>
  dplyr::summarise(sets = list(sort(unique(set))), .groups = "drop")

# ------------------- Disjoint (exact) region counts ONLY -------------------
keys <- names(sets_raw)  # A,B[,C[,D]]
all_region_labels <- combination_labels(keys)

# Exact-disjoint counts: components whose set list equals the combo (no extras)
exact_counts <- sapply(all_region_labels, function(lbl) {
  combo <- unlist(strsplit(lbl, "&", fixed = TRUE))
  sum(vapply(comp_df$sets, function(s) setequal(s, combo), logical(1)))
})
names(exact_counts) <- all_region_labels

# ------------------- Plot (disjoint input) -------------------
fit <- euler(exact_counts, input = "disjoint", shape = "circle")

palette4 <- c("#5AA3D1", "#7DC97D", "#D49B6A", "#B39DDB")
fills <- list(fill = palette4[seq_along(keys)], alpha = 0.6)

png_file <- paste0(opt$`out-prefix`, ".euler.annotated.png")
png(png_file, width = 1800, height = 1200, res = 200)
plot(
  fit,
  fills = fills,
  labels = list(unname(plot_labels[keys])),
  quantities = list(type = c("counts","percent"), font = 2, round = 1),
  legend = list(labels = unname(plot_labels[keys]), side = "right"),
  edges = list(lwd = 0)
)
dev.off()

png_file_clean <- paste0(opt$`out-prefix`, ".euler.clean.png")
png(png_file_clean, width = 1800, height = 1200, res = 200)
plot(
  fit,
  fills = fills,
  labels = FALSE,
  quantities = FALSE,
  legend = FALSE,
  edges = list(lwd = 0)
)
dev.off()

# ------------------- Summaries (disjoint only) -------------------
union_total <- sum(exact_counts)
region_df <- data.frame(
  region        = names(exact_counts),
  n_components  = as.integer(exact_counts),
  union_percent = if (union_total > 0) round(100 * exact_counts / union_total, 2) else NA_real_,
  stringsAsFactors = FALSE
)

set_sizes <- data.frame(
  set = unname(plot_labels[keys]),
  key = keys,
  n_elements = vapply(sets_raw, length, integer(1)),
  stringsAsFactors = FALSE
)

# Pairwise element-wise overlaps (diagnostic; not used for Euler)
names(sets_raw) <- keys
ov_mat <- pairwise_overlap_matrix(sets_raw, ignore.strand = opt$`ignore-strand`)

mat_to_df <- function(M, value_name) {
  as.data.frame(as.table(M), stringsAsFactors = FALSE) |>
    dplyr::rename(row = Var1, col = Var2, !!value_name := Freq) |>
    dplyr::mutate(row_label = unname(plot_labels[row]),
                  col_label = unname(plot_labels[col]))
}
ov_df <- mat_to_df(ov_mat, "overlap_count")

summary_tbl <- dplyr::bind_rows(
  Euler_regions    = region_df,
  Set_sizes        = set_sizes,
  Pairwise_overlap = ov_df,
  .id = "Block"
)

out_tsv <- paste0(opt$`out-prefix`, ".summary.tsv")
readr::write_tsv(summary_tbl, out_tsv)

# ------------------- Write BEDs for all exact combinations -------------------
# One union span per connected component, grouped by exact region label
split_by_comp <- GenomicRanges::split(ALL, comp)   # GRangesList
comp_union <- unlist(range(split_by_comp))         # GRanges, one row per comp
mcols(comp_union)$comp <- as.integer(names(comp_union))

# Map component -> exact label like "A&B"
lab_vec <- vapply(comp_df$sets, function(s) paste(s, collapse = "&"), character(1))
comp_map <- setNames(lab_vec, comp_df$comp)
mcols(comp_union)$region_label <- unname(comp_map[as.character(mcols(comp_union)$comp)])
mcols(comp_union)$name <- paste0("comp", mcols(comp_union)$comp, "|", mcols(comp_union)$region_label)

sanitize_label <- function(lbl) gsub("&", "_", lbl, fixed = TRUE)

out_dir <- dirname(opt$`out-prefix`)
if (!dir.exists(out_dir) && nzchar(out_dir) && out_dir != ".")
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

written_files <- character(0)
for (lbl in all_region_labels) {
  idx <- which(mcols(comp_union)$region_label == lbl)
  if (length(idx) == 0L) next
  out_bed <- paste0(opt$`out-prefix`, ".region.", sanitize_label(lbl), ".bed")
  rtracklayer::export(comp_union[idx], con = out_bed, format = "BED")
  written_files <- c(written_files, out_bed)
}

# ------------------- console report -------------------
cat("\n== Euler (component-based) exact-region counts ==\n"); print(region_df)
cat("\n== Set sizes (input intervals; no midpoint conversion) ==\n"); print(set_sizes)
cat("\n== Pairwise overlaps (element-wise, diagnostic) ==\n"); print(utils::head(ov_df, 8))
cat("\nSaved plots: ", png_file, " | ", png_file_clean, "\n", sep = "")
cat("Saved summary: ", out_tsv, "\n", sep = "")
if (length(written_files)) {
  cat("Saved BEDs (exact regions):\n - ", paste(basename(written_files), collapse = "\n - "), "\n", sep = "")
} else {
  cat("No non-empty exact-region BEDs to write.\n")
}
cat(paste0(
  "\nNotes:\n",
  " - Inputs are used as-is; there is **no midpoint conversion and no resizing**.\n",
  " - Only the first three BED fields are used (chrom, start, end). Extra columns are ignored; strand is set to '*'.\n",
  " - Euler plot, summary, and region BEDs are all derived from the same **disjoint (exact)** component counts.\n"
))