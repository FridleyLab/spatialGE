# R/STintegrate_harmony.R
# Batch correction of multi-sample ST data with Harmony.
# Uses the helpers defined in STqc_spotsweeper.R (.sg_require_pkg, .sg_get_counts, ...).

#' Harmony batch correction across tissue sections
#'
#' Pools the transformed expression of the selected samples, selects highly
#' variable genes, runs PCA, then runs Harmony on the PCs to remove the effect of
#' one or more batch variables. Raw PCs and Harmony-corrected PCs are stored as
#' columns of \code{x@spatial_meta[[sample]]} (\code{<name>_1 ... <name>_k}),
#' so no new slot is required and they can be used like any other spot-level
#' covariate.
#'
#' Requires normalized data: run \code{transform_data()} first.
#'
#' @param x An STlist with \code{@tr_counts} populated.
#' @param vars_use Batch variable(s). Use \code{"sample_id"} (default) to treat each
#'   sample as a batch; otherwise names of columns in \code{@spatial_meta} (spot level)
#'   or in \code{@sample_meta} (sample level, e.g. "slide").
#' @param samples Samples to include. Default: all.
#' @param n_hvg Number of highly variable genes used for PCA.
#' @param n_pcs Number of principal components.
#' @param theta,lambda,sigma Harmony parameters (NULL = Harmony defaults).
#' @param max_iter Maximum Harmony iterations.
#' @param seed Random seed.
#' @param name Prefix for the stored embedding columns.
#' @return The STlist with \code{<name>_1..k} (corrected) and \code{<name>_pca_1..k}
#'   (uncorrected) columns in \code{@spatial_meta}.
#' @export
STintegrate_harmony <- function(x,
                                vars_use = "sample_id",
                                samples = NULL,
                                n_hvg = 2000,
                                n_pcs = 30,
                                theta = NULL,
                                lambda = NULL,
                                sigma = 0.1,
                                max_iter = 10,
                                seed = 1,
                                name = "harmony") {

  .sg_require_pkg("harmony")
  samples <- .sg_resolve_samples(x, samples)
  if (length(samples) < 2) stop("Harmony needs at least two samples.", call. = FALSE)

  # 1. Pool transformed expression over genes shared by all samples
  mats  <- lapply(samples, function(s) .sg_get_counts(x, s, transformed = TRUE))
  genes <- Reduce(intersect, lapply(mats, rownames))
  if (length(genes) < max(n_pcs, 10)) stop("Too few genes shared across samples.", call. = FALSE)
  mats   <- lapply(mats, function(m) m[genes, , drop = FALSE])
  pooled <- do.call(cbind, mats)
  if (anyDuplicated(colnames(pooled))) {
    # spot ids can repeat across samples; make them unique for the pooled matrix
    colnames(pooled) <- unlist(Map(function(m, s) paste(s, colnames(m), sep = "::"), mats, samples))
  }
  key <- colnames(pooled)

  # 2. Spot-level batch metadata aligned to `pooled`
  meta <- do.call(rbind, lapply(samples, function(s) {
    df <- x@spatial_meta[[s]]
    cn <- colnames(.sg_get_counts(x, s, transformed = TRUE))
    df <- df[match(cn, df$libname), , drop = FALSE]
    data.frame(sample_id = s, libname = cn, df[, setdiff(colnames(df), c("libname", "sample_id")), drop = FALSE],
               check.names = FALSE, stringsAsFactors = FALSE)
  }))
  meta <- .sg_add_sample_level_vars(x, meta, vars_use)
  missing_vars <- setdiff(vars_use, colnames(meta))
  if (length(missing_vars)) {
    stop("Batch variable(s) not found: ", paste(missing_vars, collapse = ", "),
         ". Available spot-level columns include: ",
         paste(utils::head(colnames(meta), 15), collapse = ", "), call. = FALSE)
  }
  for (v in vars_use) {
    if (length(unique(meta[[v]])) < 2) stop("`", v, "` has a single level; nothing to integrate.", call. = FALSE)
  }
  rownames(meta) <- key

  # 3. HVGs and PCA
  set.seed(seed)
  gv  <- .sg_row_vars(pooled)
  hvg <- names(sort(gv, decreasing = TRUE))[seq_len(min(n_hvg, length(gv)))]
  pca <- .sg_pca_embed(t(pooled[hvg, , drop = FALSE]), n_pcs)

  # 4. Harmony
  harm <- harmony::RunHarmony(
    data_mat  = pca,
    meta_data = meta,
    vars_use  = vars_use,
    theta     = theta,
    lambda    = lambda,
    sigma     = sigma,
    max_iter  = max_iter,
    verbose   = FALSE
  )
  harm <- as.matrix(harm)
  rownames(harm) <- rownames(pca)
  colnames(harm) <- paste0(name, "_", seq_len(ncol(harm)))
  colnames(pca)  <- paste0(name, "_pca_", seq_len(ncol(pca)))

  # 5. Store per sample in spatial_meta (match on libname)
  for (s in samples) {
    rows <- which(meta$sample_id == s)
    ids  <- meta$libname[rows]
    for (j in seq_len(ncol(harm))) {
      x <- .sg_set_meta_col(x, s, colnames(harm)[j], stats::setNames(harm[rows, j], ids))
    }
    for (j in seq_len(ncol(pca))) {
      x <- .sg_set_meta_col(x, s, colnames(pca)[j], stats::setNames(pca[rows, j], ids))
    }
  }
  message("Harmony: ", length(samples), " samples, ", nrow(harm), " spots, ", ncol(harm),
          " PCs; integrated over: ", paste(vars_use, collapse = ", "))
  x
}

#' Retrieve a stored embedding as a matrix
#' @param x STlist with an embedding stored by \code{STintegrate_harmony()}.
#' @param name Prefix used when computing it. Use \code{paste0(name, "_pca")} for uncorrected PCs.
#' @param samples Samples to include. Default: all.
#' @return Matrix with one row per spot (rownames \code{sample::libname}).
#' @export
get_embedding <- function(x, name = "harmony", samples = NULL) {
  samples <- .sg_resolve_samples(x, samples)
  out <- lapply(samples, function(s) {
    df <- x@spatial_meta[[s]]
    cols <- grep(paste0("^", name, "_[0-9]+$"), colnames(df), value = TRUE)
    if (!length(cols)) return(NULL)
    cols <- cols[order(as.integer(sub(".*_", "", cols)))]
    m <- as.matrix(df[, cols, drop = FALSE])
    rownames(m) <- paste(s, df$libname, sep = "::")
    m
  })
  out <- Filter(Negate(is.null), out)
  if (!length(out)) stop("No embedding '", name, "' found.", call. = FALSE)
  do.call(rbind, out)
}

# ---- internal helpers ---------------------------------------------------------

# If a requested variable is not a spot-level column, try @sample_meta (matched on sample name).
.sg_add_sample_level_vars <- function(x, meta, vars_use) {
  need <- setdiff(vars_use, colnames(meta))
  if (!length(need)) return(meta)
  sm <- tryCatch(x@sample_meta, error = function(e) NULL)
  if (!is.data.frame(sm)) return(meta)
  sm_key <- if ("sample_name" %in% colnames(sm)) as.character(sm$sample_name) else rownames(sm)
  for (v in intersect(need, colnames(sm))) {
    meta[[v]] <- sm[[v]][match(meta$sample_id, sm_key)]
  }
  meta
}

.sg_row_vars <- function(m) {
  if (inherits(m, "sparseMatrix")) {
    n  <- ncol(m)
    mu <- Matrix::rowMeans(m)
    pmax(Matrix::rowMeans(m^2) - mu^2, 0) * n / (n - 1)   # sample variance, same as stats::var
  } else {
    apply(m, 1, stats::var)
  }
}

.sg_pca_embed <- function(spots_by_genes, n_pcs) {
  X <- scale(as.matrix(spots_by_genes), center = TRUE, scale = TRUE)
  X[!is.finite(X)] <- 0
  n_pcs <- min(n_pcs, ncol(X) - 1, nrow(X) - 1)
  emb <- if (requireNamespace("irlba", quietly = TRUE)) {
    irlba::prcomp_irlba(X, n = n_pcs, center = FALSE, scale. = FALSE)$x
  } else {
    stats::prcomp(X, rank. = n_pcs, center = FALSE, scale. = FALSE)$x
  }
  rownames(emb) <- rownames(spots_by_genes)
  colnames(emb) <- paste0("PC", seq_len(ncol(emb)))
  emb
}
