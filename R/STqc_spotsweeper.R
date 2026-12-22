# R/STqc_spotsweeper.R
# Spatially-aware spot QC for spatialGE using SpotSweeper (Bioconductor).
#
# STlist layout used here (taken from the package vignettes):
#   x@counts[[sample]]        raw counts, genes x spots (colnames = spot ids / "libname")
#   x@tr_counts[[sample]]     transformed counts, same orientation (after transform_data())
#   x@spatial_meta[[sample]]  data.frame with columns libname, xpos, ypos, total_counts, ...
#                             (extra columns such as cell_type, STniche_DTC, stclust_* live here)

#' Spatially-aware spot QC with SpotSweeper
#'
#' Flags spots whose library size, number of detected genes, or mitochondrial
#' percentage is an outlier relative to their spatial neighbours, using
#' \code{SpotSweeper::localOutliers()}. Results are stored as logical columns in
#' \code{x@spatial_meta[[sample]]}; flagged spots can optionally be removed.
#'
#' SpotSweeper was designed for spot-based data (e.g. 10x Visium). For
#' single-cell platforms (CosMx, Xenium) the neighbourhood size should be
#' reduced and results interpreted with care.
#'
#' @param x An STlist (in memory; see \code{STlist_to_memory()} for disk-backed objects).
#' @param samples Sample names (or indices) to process. Default: all.
#' @param metrics Any of \code{"sum"}, \code{"detected"}, \code{"subsets_mito_percent"}.
#' @param direction One of "lower", "higher", "both"; recycled across \code{metrics}.
#' @param n_neighbors Number of spatial neighbours (SpotSweeper default 36).
#' @param log Log-transform \code{sum} and \code{detected} before outlier detection.
#' @param cutoff Number of median absolute deviations used for the outlier call.
#' @param mito_pattern Regex for mitochondrial genes (only used for "subsets_mito_percent").
#' @param remove If TRUE, remove flagged spots from counts, transformed counts and spatial metadata.
#' @param workers Number of workers passed to SpotSweeper.
#' @return The STlist, with columns \code{spotsweeper_<metric>} and
#'   \code{spotsweeper_outlier} added to \code{@spatial_meta}.
#' @export
STqc_spotsweeper <- function(x,
                             samples = NULL,
                             metrics = c("sum", "detected"),
                             direction = "lower",
                             n_neighbors = 36,
                             log = TRUE,
                             cutoff = 3,
                             mito_pattern = "^MT-",
                             remove = FALSE,
                             workers = 1) {

  .sg_require_pkg("SpotSweeper")
  .sg_require_pkg("SpatialExperiment")
  .sg_require_pkg("SummarizedExperiment")
  .sg_require_pkg("S4Vectors")

  metrics <- match.arg(metrics, c("sum", "detected", "subsets_mito_percent"), several.ok = TRUE)
  direction <- rep_len(direction, length(metrics))
  samples <- .sg_resolve_samples(x, samples)

  for (s in samples) {
    counts <- .sg_get_counts(x, s)
    meta   <- x@spatial_meta[[s]]
    .sg_check_cols(meta, c("libname", "xpos", "ypos"), s)

    spots  <- intersect(colnames(counts), meta$libname)
    if (length(spots) < n_neighbors + 1) {
      stop("Sample '", s, "' has ", length(spots), " spots; need more than n_neighbors (",
           n_neighbors, "). Lower `n_neighbors`.", call. = FALSE)
    }
    counts <- counts[, spots, drop = FALSE]
    coords <- as.matrix(meta[match(spots, meta$libname), c("xpos", "ypos")])
    rownames(coords) <- spots

    qc <- data.frame(
      sum      = as.numeric(Matrix::colSums(counts)),
      detected = as.numeric(Matrix::colSums(counts > 0)),
      row.names = spots
    )
    if ("subsets_mito_percent" %in% metrics) {
      is_mt <- grepl(mito_pattern, rownames(counts), ignore.case = TRUE)
      if (!any(is_mt)) {
        stop("No genes match mito_pattern '", mito_pattern, "' in sample '", s,
             "'. Remove 'subsets_mito_percent' from `metrics` (common for probe-based panels).",
             call. = FALSE)
      }
      qc$subsets_mito_percent <- 100 * as.numeric(Matrix::colSums(counts[is_mt, , drop = FALSE])) / qc$sum
    }

    spe <- SpatialExperiment::SpatialExperiment(
      assays        = list(counts = counts),
      colData       = S4Vectors::DataFrame(qc, sample_id = s, row.names = spots),
      spatialCoords = coords
    )

    flag_any <- stats::setNames(rep(FALSE, length(spots)), spots)
    for (i in seq_along(metrics)) {
      m <- metrics[i]
      spe <- SpotSweeper::localOutliers(
        spe,
        metric      = m,
        direction   = direction[i],
        n_neighbors = n_neighbors,
        samples     = "sample_id",
        log         = log && m %in% c("sum", "detected"),
        cutoff      = cutoff,
        workers     = workers
      )
      out_col <- paste0(m, "_outliers")
      cd <- SummarizedExperiment::colData(spe)
      if (!out_col %in% colnames(cd)) {
        stop("SpotSweeper did not return column '", out_col,
             "'. Check ?SpotSweeper::localOutliers for the installed version's output names.",
             call. = FALSE)
      }
      out <- as.logical(cd[[out_col]])
      out[is.na(out)] <- FALSE
      names(out) <- spots
      x <- .sg_set_meta_col(x, s, paste0("spotsweeper_", m), out)
      flag_any <- flag_any | out
    }
    x <- .sg_set_meta_col(x, s, "spotsweeper_outlier", flag_any)
    message(s, ": ", sum(flag_any), " of ", length(flag_any), " spots flagged (",
            round(100 * mean(flag_any), 1), "%)")
  }

  if (remove) {
    for (s in samples) x <- .sg_drop_flagged(x, s, "spotsweeper_outlier")
  }
  x
}

# ---- shared helpers (also used by STintegrate_harmony.R) ---------------------

.sg_require_pkg <- function(pkg) {
  if (!requireNamespace(pkg, quietly = TRUE)) {
    stop("Package '", pkg, "' is required. Install with BiocManager::install('", pkg,
         "') (Bioconductor) or install.packages('", pkg, "') (CRAN).", call. = FALSE)
  }
}

.sg_resolve_samples <- function(x, samples) {
  all_s <- names(x@spatial_meta)
  if (is.null(samples)) return(all_s)
  if (is.numeric(samples)) samples <- all_s[samples]
  bad <- setdiff(samples, all_s)
  if (length(bad)) stop("Unknown sample(s): ", paste(bad, collapse = ", "), call. = FALSE)
  samples
}

.sg_check_cols <- function(df, cols, sample) {
  miss <- setdiff(cols, colnames(df))
  if (length(miss)) {
    stop("Sample '", sample, "': spatial_meta lacks column(s): ", paste(miss, collapse = ", "),
         call. = FALSE)
  }
}

.sg_is_backed <- function(x) {
  # spatialGE exports is_backed(); fall back to FALSE if unavailable
  tryCatch(isTRUE(is_backed(x)), error = function(e) FALSE)
}

.sg_get_counts <- function(x, sample, transformed = FALSE) {
  if (.sg_is_backed(x)) {
    stop("This STlist is disk-backed. Load it into memory first with STlist_to_memory().",
         call. = FALSE)
  }
  m <- if (transformed) x@tr_counts[[sample]] else x@counts[[sample]]
  if (is.null(m) || length(m) == 0) {
    stop(if (transformed) "No transformed counts for sample '" else "No counts for sample '",
         sample, "'", if (transformed) ". Run transform_data() first." else ".", call. = FALSE)
  }
  m
}

# Add/overwrite a column in spatial_meta[[sample]], matching on `libname`.
# `values` is a named vector (names = libname); spots not in `values` get NA.
.sg_set_meta_col <- function(x, sample, name, values) {
  df <- x@spatial_meta[[sample]]
  df[[name]] <- unname(values[match(df$libname, names(values))])
  x@spatial_meta[[sample]] <- df
  x
}

# Remove spots flagged TRUE in `flag_col` from counts, transformed counts and spatial_meta.
.sg_drop_flagged <- function(x, sample, flag_col) {
  df <- x@spatial_meta[[sample]]
  if (!flag_col %in% colnames(df)) stop("Column '", flag_col, "' not found for sample '", sample, "'.", call. = FALSE)
  drop <- df$libname[which(df[[flag_col]] %in% TRUE)]
  if (!length(drop)) return(x)
  keep_meta <- !(df$libname %in% drop)
  x@spatial_meta[[sample]] <- df[keep_meta, , drop = FALSE]
  cn <- x@counts[[sample]]
  if (!is.null(cn) && length(cn)) x@counts[[sample]] <- cn[, !(colnames(cn) %in% drop), drop = FALSE]
  tr <- tryCatch(x@tr_counts[[sample]], error = function(e) NULL)
  if (!is.null(tr) && length(tr)) x@tr_counts[[sample]] <- tr[, !(colnames(tr) %in% drop), drop = FALSE]
  message(sample, ": removed ", length(drop), " spots. Re-run transform_data() if you need ",
          "normalization recomputed on the retained spots.")
  x
}
