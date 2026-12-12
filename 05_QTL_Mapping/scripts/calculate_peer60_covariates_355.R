#!/usr/bin/env Rscript

default_expr <- "QTL/cpc2.355.expression.for_qtl_sorted_normalized.bed"
default_cov <- "QTL/QTL_cov_355_PC5.txt"
default_peer_only <- "QTL/QTL_cov_355_PC5.peer60_only.txt"
default_alpha <- "QTL/QTL_cov_355_PC5.peer60_alpha.txt"

write_table <- function(data, path, index_name) {
  con <- file(path, open = "wt")
  on.exit(close(con), add = TRUE)
  header <- c(index_name, colnames(data))
  writeLines(paste(header, collapse = "\t"), con = con)
  write.table(
    data,
    file = con,
    sep = "\t",
    quote = FALSE,
    col.names = FALSE
  )
}

parse_args <- function(args) {
  opts <- list(
    expr = default_expr,
    cov = default_cov,
    out = default_cov,
    peer_only = default_peer_only,
    alpha = default_alpha,
    nk = 60L,
    seed = 1L,
    max_iter = 1000L,
    lib = NULL
  )

  if (length(args) == 0L) {
    return(opts)
  }

  if (length(args) %% 2L != 0L) {
    stop("Arguments must be passed as --key value pairs.", call. = FALSE)
  }

  for (idx in seq(1L, length(args), by = 2L)) {
    key <- args[[idx]]
    value <- args[[idx + 1L]]
    if (!startsWith(key, "--")) {
      stop(sprintf("Unknown argument format: %s", key), call. = FALSE)
    }
    key <- sub("^--", "", key)
    if (!key %in% names(opts)) {
      stop(sprintf("Unknown argument: --%s", key), call. = FALSE)
    }
    if (key %in% c("nk", "seed", "max_iter")) {
      opts[[key]] <- as.integer(value)
    } else {
      opts[[key]] <- value
    }
  }

  opts
}

read_expression_matrix <- function(path) {
  expr_df <- read.table(
    path,
    sep = "\t",
    header = TRUE,
    check.names = FALSE,
    quote = "",
    comment.char = "",
    stringsAsFactors = FALSE
  )

  if (ncol(expr_df) < 5L) {
    stop("Expression BED must contain 4 annotation columns followed by sample columns.", call. = FALSE)
  }

  expr_ids <- expr_df[[4L]]
  expr_mat <- as.matrix(expr_df[, -(1:4), drop = FALSE])
  storage.mode(expr_mat) <- "double"
  rownames(expr_mat) <- expr_ids
  t(expr_mat)
}

read_covariates <- function(path) {
  cov_df <- read.table(
    path,
    sep = "\t",
    header = TRUE,
    row.names = 1,
    check.names = FALSE,
    quote = "",
    comment.char = "",
    stringsAsFactors = FALSE
  )
  cov_df[] <- lapply(cov_df, as.numeric)
  as.data.frame(cov_df, check.names = FALSE)
}

main <- function() {
  opts <- parse_args(commandArgs(trailingOnly = TRUE))

  if (!is.null(opts$lib)) {
    dir.create(opts$lib, recursive = TRUE, showWarnings = FALSE)
    .libPaths(c(normalizePath(opts$lib, mustWork = FALSE), .libPaths()))
  }

  suppressPackageStartupMessages(library(peer, quietly = TRUE))

  set.seed(opts$seed)

  message("Reading expression matrix: ", opts$expr)
  expr_samples_by_genes <- read_expression_matrix(opts$expr)
  n_samples <- nrow(expr_samples_by_genes)
  n_genes <- ncol(expr_samples_by_genes)
  message("Loaded ", n_samples, " samples and ", n_genes, " genes.")

  if (opts$nk <= 0L) {
    stop("--nk must be a positive integer.", call. = FALSE)
  }
  if (opts$nk >= n_samples) {
    stop(sprintf("--nk (%d) must be smaller than the number of samples (%d).", opts$nk, n_samples), call. = FALSE)
  }

  message("Reading covariates: ", opts$cov)
  cov_df <- read_covariates(opts$cov)

  if (!identical(colnames(cov_df), rownames(expr_samples_by_genes))) {
    stop("Sample IDs or sample order differ between the expression matrix and covariate file.", call. = FALSE)
  }

  message("Estimating ", opts$nk, " PEER factors.")
  model <- PEER()
  invisible(PEER_setNk(model, opts$nk))
  invisible(PEER_setPhenoMean(model, expr_samples_by_genes))
  invisible(PEER_setNmax_iterations(model, opts$max_iter))
  runtime <- system.time(PEER_update(model))

  peer_x <- PEER_getX(model)
  peer_alpha <- PEER_getAlpha(model)

  peer_names <- sprintf("PEER%02d", seq_len(ncol(peer_x)))
  rownames(peer_x) <- rownames(expr_samples_by_genes)
  colnames(peer_x) <- peer_names

  peer_df <- as.data.frame(t(peer_x), check.names = FALSE)
  colnames(peer_df) <- rownames(expr_samples_by_genes)
  rownames(peer_df) <- peer_names

  alpha_df <- data.frame(
    Alpha = as.numeric(peer_alpha[, 1L]),
    Relevance = 1 / as.numeric(peer_alpha[, 1L]),
    row.names = peer_names,
    check.names = FALSE
  )

  existing_peer_rows <- grepl("^PEER[0-9]+$", rownames(cov_df))
  if (any(existing_peer_rows)) {
    message("Removing ", sum(existing_peer_rows), " existing PEER rows before appending the new set.")
    cov_df <- cov_df[!existing_peer_rows, , drop = FALSE]
  }

  combined_df <- rbind(cov_df, peer_df)

  write_table(peer_df, opts$peer_only, "id")
  write_table(alpha_df, opts$alpha, "id")
  write_table(combined_df, opts$out, "id")

  message(sprintf("PEER runtime: %.2f sec elapsed.", runtime[["elapsed"]]))
  message("Wrote PEER-only covariates to: ", opts$peer_only)
  message("Wrote PEER alpha summary to: ", opts$alpha)
  message("Updated combined covariates at: ", opts$out)
}

main()