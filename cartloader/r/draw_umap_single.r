suppressPackageStartupMessages({
  library(argparse)
  library(data.table)
})

#script_path <- normalizePath(sub("^--file=", "", commandArgs(trailingOnly = FALSE)[grep("^--file=", commandArgs(trailingOnly = FALSE))]))
#script_dir <- dirname(script_path)
script_dir <- this.path::this.dir()
cartloader_root <- dirname(script_dir)
default_cmap <- file.path(cartloader_root, "assets", "fixed_color_map_256.tsv")
source(file.path(script_dir, "umap_utils.r"))

parser <- ArgumentParser(description = "Draw one UMAP scatter plot for each factor")
parser$add_argument("--input",                type = "character",   required = TRUE,
                    help = "Path to TSV containing UMAP coordinates and metadata")
parser$add_argument("--out-prefix",                  type = "character",   required = TRUE,
                    help = "Output prefix")
parser$add_argument("--mode",                 type="character",     default="prob",
                    help = paste0(
                        "How to color the hexagons/cells:",
                        "'binary' = highlight hexagons/cells that belong to the current factor;",
                        "'prob'   = color hexagons/cells by their probability for the factor;",
                        "'both'   = generate both.",
                        "Default: prob"))
parser$add_argument("--subtitle",             type = "character",   default = NULL,
                    help = "Optional identifier used as the subtitle for the generated plot")

cmapgrp <- parser$add_argument_group("Optional Color Map Parameters.")
cmapgrp$add_argument("--cmap",                 type = "character", default = NULL,
                    help = "TSV with colour map for binary mode. If omitted, use a fixed color map from cartloader (used if --mode is binary or both)")
cmapgrp$add_argument("--cmap-colname-factor",  type = "character", default = "Name",
                    help = "Column name in colour map for factor labels (default: Name) (used if --mode is binary or both)")
cmapgrp$add_argument("--cmap-colname-hex",     type = "character", default = "Color_hex",
                    help = "Column name in colour map for hex values (default: Color_hex) (used if --mode is binary or both)")
cmapgrp$add_argument("--missing-colour",       type = "character", default = "#a1a1a1ff",
                    help = "Hex colour to use for missing factor levels (default: #a1a1a1ff)")
cmapgrp$add_argument("--prob-palette",        type = "character", default = "viridis",
                    help = "Viridis palette option for probability mode (e.g., viridis, magma, plasma, inferno, cividis, turbo). Default: viridis (used if --mode is prob or both)")

tsvcolname <- parser$add_argument_group("Optional Input Column Name Parameters")
tsvcolname$add_argument("--tsv-colname-umap1",       type = "character",   default = "UMAP1",
                    help = "Column name for UMAP X coordinate (default: UMAP1)")
tsvcolname$add_argument("--tsv-colname-umap2",       type = "character",   default = "UMAP2",
                    help = "Column name for UMAP Y coordinate (default: UMAP2)")
tsvcolname$add_argument("--tsv-colname-factor",   type = "character",   default = "topK",
                    help = "Column name in input used to colour the scatter (default: topK)")
tsvcolname$add_argument("--tsv-colname-prob",    type = "character",   default = "topP",
                    help = "Column name for probability (used when --mode is prob or both; default: topP)")

plotgrp <- parser$add_argument_group("Optional Plot Parameters")
plotgrp$add_argument("--dpi",           type = "integer",  default = 300,
                    help = "DPI for the generated plot (default: 300)")
plotgrp$add_argument("--base-dim",      type = "double", default = 2,
                    help = "Baseline inches per panel added before scaling for auto-computed dimension (default: 2)")
plotgrp$add_argument("--scale-factor",  type = "double", default = 0.1,
                    help = "Inches per data unit of span for auto-computed dimension (default: 0.1)")
plotgrp$add_argument("--min-dim",       type = "double", default = 2,
                    help = "Minimum size in inches per panel for auto-computed dimension (default: 2)")
plotgrp$add_argument("--max-dim",       type = "double", default = 15,
                    help = "Maximum size in inches per panel for auto-computed dimension (default: 15)")
plotgrp$add_argument("--plot-dim",      type = "double", default = NULL,
                    help = "Manual defined single plot size in inches (used for BOTH width and height) because it uses a 1:1 aspect. If omitted, the size is auto-computed from data span.")
plotgrp$add_argument("--outlier-sd-detect", type = "double", default = 5,
                    help = "Lenient threshold that decides whether UMAP outliers exist: a point whose UMAP1 or UMAP2 lies more than this many SDs from the axis mean (mean and SD computed without the most extreme --outlier-max-frac of points). With no such point, every point is rendered (default: 5). 0 disables outlier removal.")
plotgrp$add_argument("--outlier-sd-remove", type = "double", default = 3,
                    help = "Once outliers are detected, every point beyond this many SDs is dropped, so the panels are sized to the main body (default: 3)")
plotgrp$add_argument("--outlier-max-frac", type = "double", default = 0.01,
                    help = "Failsafe: if more than this fraction of points lies beyond --outlier-sd-detect, they are treated as real structure rather than outliers and every point is rendered (default: 0.01)")
plotgrp$add_argument("--max-background-points", type = "double", default = 2e7,
                    help = "Cap on the grey background points summed over all panels (default: 2e7). Each panel's background is a random sample of the points, of size this value divided by the number of panels, when there are more points than that; the points of a panel's own factor are always all drawn. Without a cap, points x panels rows can pass R's 2^31 limit and crash")
plotgrp$add_argument("--max-megapixels", type = "double", default = 700,
                    help = "Last resort: an image larger than this many megapixels is rendered at a lower DPI (default: 700, just under the ~716 Mpx at which the PNG device's RGB buffer reaches 2^31 bytes and fails)")

args <- parser$parse_args()

if (!file.exists(args$input)) {
  stop("Input file not found: ", args$input)
}

log_message("Rendering per-factor UMAP plots")
log_message(sprintf("Reading Input: %s", args$input))

plot_dt <- fread(args$input, sep = "\t", header = TRUE)
## remove the leading '#' in the first column name if exists
setnames(plot_dt, 1, sub("^#", "", names(plot_dt)[1]))

required_cols <- c(args$tsv_colname_umap1, args$tsv_colname_umap2, args$tsv_colname_factor)
missing_cols <- setdiff(required_cols, names(plot_dt))
if (length(missing_cols) > 0) {
  stop(sprintf(
    "Input is missing required columns: %s",
    paste(missing_cols, collapse = ", ")
  ))
}

## Panel size (inches) and panel count this script renders for a set of points, and the
## resulting image size: one panel per factor level, laid out on a near-square grid.
panel_dim_for <- function(dt) {
  if (!is.null(args$plot_dim)) return(args$plot_dim)
  auto_plot_dimension(dt[[args$tsv_colname_umap1]], dt[[args$tsv_colname_umap2]],
                      base_dim = args$base_dim, scale_factor = args$scale_factor,
                      min_dim = args$min_dim, max_dim = args$max_dim)
}
image_megapixels <- function(dim, n_panels, dpi) {
  ncol <- ceiling(sqrt(n_panels))
  nrow <- ceiling(n_panels / ncol)
  (dim * ncol * dpi) * (dim * nrow * dpi) / 1e6
}

## Far-out UMAP coordinates squash every panel and inflate the auto-sized image (in the
## extreme, past what the PNG device can allocate). They are handled in two steps:
##  (1) detect with the lenient --outlier-sd-detect. With no point beyond it, or with more
##      than --outlier-max-frac of points beyond it (real structure, not outliers), every
##      point is rendered;
##  (2) otherwise drop every point beyond the stricter --outlier-sd-remove, so the panels
##      are sized to the main body.
if (args$outlier_sd_detect > 0) {
  if (args$outlier_sd_remove <= 0) {
    stop("--outlier-sd-remove must be positive")
  }
  score <- umap_sd_score(plot_dt[[args$tsv_colname_umap1]], plot_dt[[args$tsv_colname_umap2]],
                         trim = args$outlier_max_frac)
  n <- length(score)
  n_far <- sum(score > args$outlier_sd_detect)
  if (n_far > args$outlier_max_frac * n) {
    log_message(sprintf("%d points (%.2f%%) lie beyond %g SD, more than --outlier-max-frac %g; keeping them as real structure",
                        n_far, 100 * n_far / n, args$outlier_sd_detect, args$outlier_max_frac))
  } else if (n_far > 0) {
    keep <- score <= args$outlier_sd_remove
    log_message(sprintf("%d points lie beyond %g SD; dropping %d of %d points (%.3f%%) beyond %g SD as UMAP outliers",
                        n_far, args$outlier_sd_detect, sum(!keep), n, 100 * mean(!keep), args$outlier_sd_remove))
    plot_dt <- plot_dt[keep]
  }
}

if (args$mode != "prob"){
  cmap_dt <- load_colormap(
    cmap_path = args$cmap,
    name_col  = args$cmap_colname_factor,
    hex_col   = args$cmap_colname_hex,
    default_cmap_path = default_cmap
  )
}

if (args$mode != "prob"){
  plot_prep <- prepare_plot_data(
    plot_dt,
    factor_col    = args$tsv_colname_factor,
    cmap_dt       = cmap_dt,
    color_column  = "color_key",
    missing_colour= args$missing_colour
  )
}


if (!is.null(args$plot_dim)) {
  log_message(paste0("Use user-defined dimension : ", args$plot_dim))
  plot_dim <- args$plot_dim
}else{
  log_message("Computing dimension based on the input...")
  plot_dim  <- panel_dim_for(plot_dt)
}

## Build a single faceted plot per mode (facet = factor)

# Determine factor levels to iterate
factor_vals <- as.character(plot_dt[[args$tsv_colname_factor]])
factor_levels <- unique(factor_vals[!is.na(factor_vals) & nzchar(factor_vals)])
if (length(factor_levels) == 0) {
  stop("No factor levels found to plot.")
}
# Order levels: numeric if possible else alphabetical
suppressWarnings({ fac_nums <- as.numeric(factor_levels) })
if (all(!is.na(fac_nums))) {
  ordered_levels <- factor_levels[order(fac_nums)]
} else {
  ordered_levels <- sort(factor_levels)
}

# Grid shape to size output
grid_ncol <- ceiling(sqrt(length(ordered_levels)))
grid_nrow <- ceiling(length(ordered_levels) / grid_ncol)

# Last resort for an image that is still too large (real structure, many panels, or a
# fixed --plot-dim): lower the resolution rather than fail to allocate the PNG.
dpi <- args$dpi
mpx <- image_megapixels(plot_dim, length(ordered_levels), dpi)
if (mpx > args$max_megapixels) {
  dpi <- floor(dpi * sqrt(args$max_megapixels / mpx))
  log_message(sprintf("Image would be %.0f Mpx (limit %.0f); lowering DPI from %d to %d",
                      mpx, args$max_megapixels, args$dpi, dpi))
}

# Minimal working copy
xcol <- args$tsv_colname_umap1
ycol <- args$tsv_colname_umap2
fcol <- args$tsv_colname_factor
pcol <- args$tsv_colname_prob

dt_core <- plot_dt[, .(x = get(xcol), y = get(ycol), topf = as.character(get(fcol)))]
if (pcol %in% names(plot_dt)) {
  dt_core[, prob := as.numeric(plot_dt[[pcol]])]
} else {
  dt_core[, prob := NA_real_]
}

## Panel data. Every panel shows all points in grey with its own factor's points on top.
## The grey background is ONE table without the facet column, which ggplot repeats in every
## panel, and the highlighted points are one row per point (each belongs to one panel).
## Repeating the full table per panel instead costs points x panels rows: with millions of
## points and a couple of hundred factors that passes R's 2^31 row limit and crashes ggplot
## (segfault), so the background is also capped at --max-background-points rows in total.
n_levels <- length(ordered_levels)
bg_per_panel <- max(1, floor(args$max_background_points / n_levels))
if (nrow(dt_core) > bg_per_panel) {
  log_message(sprintf("Grey background: a random %d of %d points per panel (%d panels, --max-background-points %.0f); every point is still drawn in its own factor's panel",
                      bg_per_panel, nrow(dt_core), n_levels, args$max_background_points))
  set.seed(1)
  dt_bg <- dt_core[sort(sample.int(nrow(dt_core), bg_per_panel)), .(x, y)]
} else {
  dt_bg <- dt_core[, .(x, y)]
}
dt_hl <- dt_core[topf %in% ordered_levels]
dt_hl[, panel_factor := factor(topf, levels = ordered_levels)]

if (args$mode %in% c("binary", "both")) {
  palette <- plot_prep$color_values
  dt_hl[, color_hex := palette[as.character(panel_factor)]]
  dt_hl[is.na(color_hex), color_hex := args$missing_colour]

  p_bin <- ggplot2::ggplot() +
    ggplot2::geom_point(
      data = dt_bg,
      ggplot2::aes(x = x, y = y),
      color = args$missing_colour, size = 0.25, alpha = 0.7, shape = 16
    ) +
    ggplot2::geom_point(
      data = dt_hl,
      ggplot2::aes(x = x, y = y, color = color_hex),
      size = 0.25, alpha = 0.7, shape = 16
    ) +
    ggplot2::scale_color_identity() +
    ggplot2::facet_wrap(~ panel_factor, ncol = grid_ncol, drop = FALSE) +
    ggplot2::coord_equal() +
    theme_00(base_size = 11) +
    ggplot2::labs(title = "UMAP", subtitle = args$subtitle, x = xcol, y = ycol) +
    ggplot2::theme(legend.position = "none", 
                    panel.grid.minor = ggplot2::element_blank(),
                    plot.title = ggplot2::element_text(size = 16),
                    plot.subtitle = ggplot2::element_text(size = 12))

  out_png <- paste0(args$out_prefix, ".umap.single.binary.png")
  ggplot2::ggsave(
    out_png,
    plot = p_bin,
    width = plot_dim * grid_ncol,
    height = plot_dim * grid_nrow,
    units = "in",
    dpi = dpi,
    bg = "white",
    limitsize = FALSE
  )
  log_message(paste("Wrote:", out_png))
}

if (args$mode %in% c("prob", "both")) {
  if (!pcol %in% names(plot_dt)) {
    stop(sprintf("Required probability column '%s' is missing for prob mode.", pcol))
  }

  p_prob <- ggplot2::ggplot() +
    ggplot2::geom_point(
      data = dt_bg,
      ggplot2::aes(x = x, y = y),
      color = args$missing_colour, size = 0.25, alpha = 0.15, shape = 16
    ) +
    ggplot2::geom_point(
      data = dt_hl,
      ggplot2::aes(x = x, y = y, color = prob),
      size = 0.35, alpha = 0.9, shape = 16
    ) +
    ggplot2::scale_color_viridis_c(option = args$prob_palette, limits = c(0, 1), oob = scales::squish) +
    ggplot2::facet_wrap(~ panel_factor, ncol = grid_ncol, drop = FALSE) +
    ggplot2::coord_equal() +
    theme_00(base_size = 11) +
    ggplot2::labs(title = "UMAP", subtitle = args$subtitle, x = xcol, y = ycol, color = "Prob") +
    ggplot2::theme(panel.grid.minor = ggplot2::element_blank(),
                    plot.title = ggplot2::element_text(size = 16),
                    plot.subtitle = ggplot2::element_text(size = 12))

  out_png <- paste0(args$out_prefix, ".umap.single.prob.png")
  ggplot2::ggsave(
    out_png,
    plot = p_prob,
    width = plot_dim * grid_ncol,
    height = plot_dim * grid_nrow,
    units = "in",
    dpi = dpi,
    bg = "white",
    limitsize = FALSE
  )
  log_message(paste("Wrote:", out_png))
}

log_message("Done.")
