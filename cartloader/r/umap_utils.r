suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(uwot)
})

log_message <- function(msg) {
  cat(sprintf("[%s] %s", format(Sys.time(), "%Y-%m-%d %H:%M:%S"), msg), "\n", sep = "")
}

# Build the numeric topic matrix one column at a time, so the peak is the input
# table plus one matrix rather than several full-size intermediate copies (at
# 1.3M rows x 192 topics each copy is ~2 GB). With drop_topic_cols = TRUE each
# topic column is also removed from `df` BY REFERENCE as soon as it is copied,
# leaving the caller's data.table with only its metadata columns.
prepare_topic_matrix <- function(df, meta_cols, sqrt_transform = TRUE, zero_fill = TRUE,
                                 drop_topic_cols = FALSE) {
  topic_cols <- setdiff(names(df), meta_cols)
  if (length(topic_cols) == 0) {
    stop("No topic columns detected after excluding metadata columns.")
  }

  mat <- matrix(0, nrow = nrow(df), ncol = length(topic_cols),
                dimnames = list(NULL, topic_cols))
  n_na <- 0
  coerced_cols <- character(0)
  has_negative <- FALSE

  for (j in seq_along(topic_cols)) {
    nm <- topic_cols[j]
    col <- df[[nm]]
    if (!is.numeric(col)) {
      na_before <- sum(is.na(col))
      col <- type.convert(col, as.is = TRUE)
      if (!is.numeric(col)) {
        # columns before j were already validated (and possibly dropped from df)
        rest <- topic_cols[j:length(topic_cols)]
        non_numeric <- rest[!vapply(rest, function(x) {
          is.numeric(type.convert(df[[x]], as.is = TRUE))
        }, logical(1))]
        stop(sprintf("Topic columns must be numeric; unable to convert: %s",
                     paste(non_numeric, collapse = ", ")))
      }
      if (sum(is.na(col)) > na_before) coerced_cols <- c(coerced_cols, nm)
    }
    col <- as.numeric(col)
    if (anyNA(col)) {
      na_idx <- is.na(col)
      n_na <- n_na + sum(na_idx)
      if (isTRUE(zero_fill)) col[na_idx] <- 0
    }
    neg_idx <- which(col < 0)
    if (length(neg_idx) > 0) {
      has_negative <- TRUE
      col[neg_idx] <- 0
    }
    if (isTRUE(sqrt_transform)) col <- sqrt(col)
    mat[, j] <- col
    if (isTRUE(drop_topic_cols)) set(df, j = nm, value = NULL)
  }

  if (length(coerced_cols) > 0) {
    log_message(sprintf(
      "Warning: Non-numeric values coerced to NA in columns: %s",
      paste(coerced_cols, collapse = ", ")
    ))
  }
  if (n_na > 0) {
    log_message(sprintf("Warning: %d NA values in numeric matrix; coercing NAs to 0.", n_na))
  }
  if (has_negative) {
    log_message("Warning: negative values found; clipping to 0 before sqrt.")
  }

  list(matrix = mat, topic_cols = topic_cols)
}

# uwot's multithreaded Annoy search builds the NN index in memory, writes it to
# a file, and memory-maps that file from each worker thread. For millions of
# rows the index is several GB and the build runs for hours, so R's session
# tempdir (under /tmp unless TMPDIR is set) is a poor place for it: /tmp is often
# small, and shared nodes may reap idle /tmp entries mid-run. When that happens
# ann$save() fails silently ("Unable to open: No such file or directory"),
# file.size() returns NA, and uwot dies with "missing value where TRUE/FALSE
# needed" in its `fsize` check.
#
# umap()/umap2() accept a `tmpdir` argument for exactly this, but in uwot 0.2.4
# (and current GitHub master) both forward `tmpdir = tempdir()` to the internal
# uwot() function, so the argument is silently ignored. Until that is fixed
# upstream, redirect the one internal function that writes the index file.
# trace() is base R's supported hook for instrumenting a namespaced function:
# the tracer runs at entry, in the function's own frame, and overrides its
# `tmpdir` argument. Returns TRUE if the redirect was installed.
redirect_uwot_nn_index_dir <- function(tmp_dir) {
  ns <- asNamespace("uwot")
  target <- "annoy_search_parallel"
  if (!exists(target, envir = ns, inherits = FALSE)) {
    warning("uwot:::", target, " not found in this uwot version; the NN index ",
            "will be written to ", tempdir(), " instead of ", tmp_dir)
    return(invisible(FALSE))
  }
  tracer <- substitute(tmpdir <- TD, list(TD = tmp_dir))
  ok <- tryCatch({
    utils::capture.output(suppressMessages(
      trace(target, where = ns, tracer = tracer, print = FALSE)
    ))
    TRUE
  }, error = function(e) {
    warning("Could not redirect uwot NN index dir (", conditionMessage(e), "); ",
            "the NN index will be written to ", tempdir())
    FALSE
  })
  invisible(ok)
}

# Rough size of the on-disk Annoy index: one node of (12 + 4 * ncol) bytes per
# item, plus split nodes for the trees (~50-60% on top with the default 50 trees).
estimate_annoy_index_bytes <- function(n_items, n_dims) {
  n_items * (12 + 4 * n_dims) * 1.6
}

# Metrics uwot can hand to HNSW (RcppHNSW).
hnsw_metrics <- c("euclidean", "cosine", "correlation")

# Pick the nearest-neighbour backend. HNSW builds and searches its index on all
# threads and keeps it in memory. Annoy builds its index on ONE thread (only the
# search is parallel) and, when multithreaded, writes it to disk and memory-maps
# it, so at millions of rows it is several times slower -- and far worse when
# the index file lands on a network filesystem. Annoy stays as the fallback for
# when RcppHNSW is not installed or the metric is not one HNSW supports.
pick_nn_method <- function(metric, nn_method = "auto") {
  if (!identical(nn_method, "auto")) {
    if (identical(nn_method, "hnsw") && !requireNamespace("RcppHNSW", quietly = TRUE)) {
      stop("--nn-method hnsw requires the R package RcppHNSW: install.packages('RcppHNSW')")
    }
    return(nn_method)
  }
  if (!(metric %in% hnsw_metrics)) {
    log_message(sprintf("Metric '%s' is not supported by HNSW; using Annoy.", metric))
    return("annoy")
  }
  if (!requireNamespace("RcppHNSW", quietly = TRUE)) {
    log_message(paste("Warning: R package RcppHNSW is not installed; falling back to Annoy, whose",
                      "index build is single-threaded and slow for large inputs.",
                      "Install it with install.packages('RcppHNSW')."))
    return("annoy")
  }
  "hnsw"
}

run_umap_embedding <- function(mat, n_neighbors = 50, threads = 8, pca_dims = 0, metric = "cosine",
                               tmp_dir = NULL, nn_method = "auto", verbose = TRUE) {
  pca_arg <- if (pca_dims > 0) pca_dims else NULL
  nn_method <- pick_nn_method(metric, nn_method)
  log_message(sprintf("Nearest-neighbor method: %s (%d threads)", nn_method, threads))

  umap_args <- list(
    X            = mat,
    metric       = metric,
    n_components = 2,
    n_neighbors  = n_neighbors,
    n_threads    = threads,
    pca          = pca_arg,
    nn_method    = nn_method,
    verbose      = verbose    # per-stage timestamps (NN build/search, init, optimization)
  )

  # Only Annoy writes an on-disk index, and only when multithreaded.
  if (identical(nn_method, "annoy")) {
    if (is.null(tmp_dir) || identical(tmp_dir, "")) {
      tmp_dir <- tempdir(check = TRUE)
    }
    if (!dir.exists(tmp_dir)) {
      dir.create(tmp_dir, recursive = TRUE, showWarnings = FALSE)
    }
    if (!dir.exists(tmp_dir)) {
      stop("Could not create UMAP temporary directory: ", tmp_dir)
    }
    tmp_dir <- normalizePath(tmp_dir)

    if (threads > 1 && !identical(tmp_dir, normalizePath(tempdir()))) {
      redirect_uwot_nn_index_dir(tmp_dir)
    }
    log_message(sprintf("NN index dir: %s (estimated index size ~%.2f GB)",
                        tmp_dir, estimate_annoy_index_bytes(nrow(mat), ncol(mat)) / 1e9))
    umap_args$tmpdir <- tmp_dir   # ignored by uwot <= 0.2.4, see above; kept for when upstream fixes it
  }

  do.call(uwot::umap2, umap_args)
}

load_colormap <- function(
  cmap_path = NULL,
  name_col = "Name",
  hex_col  = "Color_hex",
  default_cmap_path = NULL,
  strict_hex = TRUE
) {
  resolved_path <- cmap_path
  if ((is.null(resolved_path) || identical(resolved_path, "")) && !is.null(default_cmap_path)) {
    resolved_path <- default_cmap_path
    log_message(sprintf("Reading default color map: %s", resolved_path))
  } else if (!is.null(resolved_path) && !identical(resolved_path, "")) {
    log_message(sprintf("Reading user provided color map: %s", resolved_path))
  }

  if (is.null(resolved_path) || identical(resolved_path, "")) {
    stop("No colormap path provided and no default available.")
  }

  if (!file.exists(resolved_path)) {
    stop(sprintf("Colormap file not found: %s", resolved_path))
  }

  cmap_dt <- fread(resolved_path, sep = "\t", header = TRUE)
  ## remove the leading '#' in the first column name if exists
  setnames(cmap_dt, 1, sub("^#", "", names(cmap_dt)[1]))

  required_cols <- c(name_col, hex_col)
  if (!all(required_cols %in% names(cmap_dt))) {
    stop(sprintf(
      "Colormap file must contain columns: %s",
      paste(required_cols, collapse = ", ")
    ))
  }

  cmap_dt <- copy(cmap_dt)
  cmap_dt[, cmap_factor := as.character(get(name_col))]
  cmap_dt[, cmap_hex := as.character(get(hex_col))]

  if (strict_hex) {
    invalid_hex <- cmap_dt[!is.na(cmap_hex) & !grepl("^#[0-9A-Fa-f]{6}$", cmap_hex), unique(cmap_hex)]
    if (length(invalid_hex) > 0) {
      stop(sprintf(
        "Invalid hex colour codes detected: %s",
        paste(invalid_hex, collapse = ", ")
      ))
    }
  }

  cmap_dt=cmap_dt[,c("cmap_factor", "cmap_hex")]

  setkey(cmap_dt, cmap_factor)
  cmap_dt
}

prepare_plot_data <- function(
  plot_dt,
  factor_col,
  cmap_dt,
  color_column = "color_key",
  missing_colour = "#BEBEBE"
) {
  if (!factor_col %in% names(plot_dt)) {
    stop(sprintf("Column '%s' is required in results to apply the colormap.", factor_col))
  }

  working_dt <- copy(plot_dt)
  # Detect true missing before normalization to control legend entry
  missing_mask <- is.na(working_dt[[factor_col]]) | working_dt[[factor_col]] == ""
  n_missing_vals <- sum(missing_mask, na.rm = TRUE)
  working_dt[, (factor_col) := as.character(get(factor_col))]
  working_dt[missing_mask, (factor_col) := "(missing)"]

  setkeyv(working_dt, factor_col)

  # joined_dt <- cmap_dt[working_dt, on = setNames(factor_col, "cmap_factor")]
  # joined_dt <- cmap_dt[working_dt, on = setNames("cmap_factor", factor_col)]
  joined_dt <- merge(
      working_dt,
      cmap_dt,
      by.x = factor_col,
      by.y = "cmap_factor",
      all.x = TRUE,
      sort = FALSE
    )

  # Assign fallback colour to any rows without a mapped hex
  joined_dt[is.na(cmap_hex), cmap_hex := missing_colour]

  # Base palette from cmap file
  base_palette <- stats::setNames(as.character(cmap_dt$cmap_hex), as.character(cmap_dt$cmap_factor))
  base_palette <- base_palette[!is.na(names(base_palette)) & names(base_palette) != "" & !is.na(base_palette)]

  # Determine levels actually used in the data
  used_levels <- as.character(sort(unique(joined_dt[[factor_col]])))

  # Add any missing used levels (no cmap mapping) with fallback colour
  missing_levels <- setdiff(used_levels, names(base_palette))
  if (length(missing_levels) > 0) {
    log_message(sprintf(
      "Warning: %d levels lack a colormap match; assigning %s. Missing levels: %s",
      length(missing_levels), missing_colour, paste(missing_levels, collapse = ", ")
    ))
  }
  add_palette <- stats::setNames(rep(missing_colour, length(missing_levels)), missing_levels)
  palette <- c(base_palette, add_palette)

  # Include the explicit "(missing)" label only if present
  has_missing_label <- n_missing_vals > 0
  if (!has_missing_label) {
    palette <- palette[names(palette) != "(missing)"]
    used_levels <- setdiff(used_levels, "(missing)")
  } else if (!"(missing)" %in% names(palette)) {
    palette <- c(palette, "(missing)" = missing_colour)
  }

  # Keep only colours for used levels and order legend labels.
  # If labels (excluding "(missing)") are numeric strings, sort numerically; otherwise alphabetical.
  used_levels <- intersect(used_levels, names(palette))
  has_missing_label <- any(used_levels == "(missing)")
  core_levels <- setdiff(used_levels, "(missing)")
  suppressWarnings({ core_nums <- as.numeric(core_levels) })
  if (length(core_levels) > 0 && all(!is.na(core_nums))) {
    ord <- order(core_nums, na.last = NA)
    ordered_core <- core_levels[ord]
  } else {
    ordered_core <- sort(core_levels)
  }
  ordered_levels <- if (has_missing_label) c(ordered_core, "(missing)") else ordered_core
  palette <- palette[ordered_levels]

  joined_dt[, (color_column) := factor(get(factor_col), levels = ordered_levels)]

  list(data = joined_dt, color_values = palette, color_column = color_column)
}

theme_00 <- function(base_size = 14) {
  theme_bw(base_size = base_size) %+replace%
    theme(
      plot.title = element_text(size = rel(1), margin = margin(0,0,5,0), hjust = 0.5),
      plot.subtitle = element_text(size = rel(0.70), hjust = 0.5),
      #axis
      axis.title = element_text(size = rel(0.85)),
      axis.text = element_text(size = rel(0.70)),
      #legend
      legend.title = element_text(size = rel(0.85)),
      legend.text = element_text(size = rel(0.70)),
      legend.key = element_rect(fill = "transparent", colour = NA),
      legend.key.size = unit(1.5, "lines"),
      legend.background = element_rect(fill = "transparent", colour = NA),
      #text
      #text=element_text(family=font, colour = "black")
    )
}


auto_plot_dimension <- function(x, y, base_dim = 4, scale_factor = 0.1, min_dim = 4, max_dim = 15) {
  range_x <- diff(range(x, na.rm = TRUE))
  range_y <- diff(range(y, na.rm = TRUE))
  max_span <- max(range_x, range_y)
  if (!is.finite(max_span) || max_span <= 0) {
    max_span <- 1
  }
  plot_dim <- base_dim + max_span * scale_factor
  min(max(plot_dim, min_dim), max_dim)
}

## Each point's distance from the UMAP centre in SD units: the larger of |x - mean| / sd
## and |y - mean| / sd. The mean and SD of each axis are computed without the most extreme
## `trim` fraction of points (trim/2 per tail), so a few far-out values cannot inflate the
## SD and hide themselves. NA coordinates score 0 (never outliers).
umap_sd_score <- function(x, y, trim = 0.01) {
  score <- rep(0, length(x))
  for (v in list(x, y)) {
    q <- quantile(v, c(trim / 2, 1 - trim / 2), na.rm = TRUE, names = FALSE)
    core <- v[!is.na(v) & v >= q[1] & v <= q[2]]
    m <- mean(core)
    s <- sd(core)
    if (!is.finite(s) || s <= 0) next
    z <- abs(v - m) / s
    z[is.na(z)] <- 0
    score <- pmax(score, z)
  }
  score
}

draw_umap_plot <- function(
  plot_data,
  color_values,
  color_column,
  subtitle = NULL,
  x_col = "UMAP1",
  y_col = "UMAP2"
) {
  p <- ggplot(plot_data, aes(x = !!sym(x_col), y = !!sym(y_col))) +
    geom_point(aes(color = !!sym(color_column)), size = 0.25, alpha = 0.35, shape = 16) +
    labs(title = "UMAP", subtitle = subtitle, x = x_col, y = y_col) +
    coord_equal() +
    theme_00(base_size = 12) +
    theme(
      panel.grid.minor = element_blank(),
      legend.position = "bottom",
      legend.title = element_blank(),
      legend.text = element_text(size = 9),
      legend.key.width = grid::unit(0.6, "lines"),
      legend.key.height = grid::unit(0.5, "lines")
    ) +
    scale_color_manual(values = color_values, na.value = "grey70", drop = TRUE) +
    guides(color = guide_legend(nrow = 3, byrow = TRUE, override.aes = list(size = 3, alpha = 1)))

  return(p)
}
