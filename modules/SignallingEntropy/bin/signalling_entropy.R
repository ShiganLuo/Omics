#!/usr/bin/env Rscript
## Signalling entropy (signalling entropy rate, SR) per sample.
##
## Reads a featureCounts count matrix, converts it to TPM (Transcripts Per
## Million), integrates each sample's expression profile into a STRING
## protein interaction network (largest connected component of the expressed
## sub-network), builds the mass-action transition matrix P_ij = A_ij E_j /
## sum_k A_ik E_k, and computes the signalling entropy rate SR = sum_i pi_i S_i
## normalised by the network's maximum entropy rate log(lambda_max).
##
## Functions are adapted from the repository analysis sources
## src/signallingEntropy/{util/LogUtil.r, util/GeneUtil.r, src/DoIntegPIN_JMK.r,
## src/CompSR_AS.r} and workflow/genome-stability/index/signallingEntropy
## (per-sample maxSR normalisation commit 0e45457); the module copy is
## self-contained (no cross-directory sourcing). Two numerical fixes vs the
## original loop: the stationary distribution uses the exact detailed-balance
## closed form pi_i propto E_i (A E)_i instead of ARPACK's left eigenvector
## (which="LM" converged to the spurious -1 eigenpair on some samples), and
## maximum entropy rate uses which="LA" on the adjacency matrix.
##
## Usage:
##   Rscript signalling_entropy.R \
##       -c GRCm39_featureCounts.tsv \
##       -n GRCm39_string_edges.tsv.gz \
##       -o outdir -t 4 --score-cutoff 0 --format png --format pdf

suppressPackageStartupMessages({
  library(argparse)
  library(data.table)
  library(Matrix)
  library(igraph)
  library(future)
  library(future.apply)
  library(ggplot2)
  library(digest)
})

log_msg <- function(level = c("INFO", "WARN", "ERROR"), ..., quit = FALSE) {
  level <- match.arg(level)
  msg <- paste(...)
  prefix <- paste0(
    "[", format(Sys.time(), "%Y-%m-%d %H:%M:%S"), "] ",
    "[", level, "] "
  )
  message(prefix, msg)
  if (quit) stop(msg, call. = FALSE)
}

VALID_FORMATS <- c("png", "pdf", "svg", "ps", "eps", "tif", "tiff",
                   "jpg", "jpeg")


#' Fail fast on unsupported image formats, listing the valid set.
validate_formats <- function(formats) {
  bad <- setdiff(formats, VALID_FORMATS)
  if (length(bad) > 0) {
    stop(sprintf("Unsupported image format(s): %s; valid: %s",
                 paste(bad, collapse = ", "),
                 paste(VALID_FORMATS, collapse = ", ")))
  }
  invisible(formats)
}


#' Strip a trailing Ensembl version suffix (ENSMUSG00000000001.5 -> ENSMUSG00000000001).
strip_version <- function(x) sub("\\.[0-9]+$", "", x)


#' Derive sample names from featureCounts column headers (BAM paths).
#'
#' Mirrors the repository normalization convention: take the token before
#' ``.Aligned`` when present, otherwise the basename without its extension.
extract_sample_name <- function(cols) {
  base <- basename(cols)
  out <- sub("\\.[^.]+$", "", base)
  aligned <- grepl("\\.Aligned", base)
  out[aligned] <- sub("(.*?)\\.Aligned.*", "\\1", base[aligned])
  out
}


#' Read a featureCounts TSV and compute TPM (genes x samples).
#'
#' TPM_i = (C_i / L_i) / sum_j (C_j / L_j) * 1e6 with L_i the feature length in
#' kb (featureCounts ``Length`` column, in bp). Gene identifiers keep their
#' Ensembl form with the version suffix stripped.
read_counts_tpm <- function(counts_path) {
  first <- readLines(counts_path, n = 1)
  skip <- if (startsWith(first, "#")) 1 else 0
  dt <- data.table::fread(counts_path, skip = skip, header = TRUE,
                          data.table = FALSE)
  required <- c("Geneid", "Length")
  if (!all(required %in% colnames(dt))) {
    stop(sprintf("featureCounts matrix must contain columns %s",
                 paste(required, collapse = ", ")))
  }
  meta_cols <- c("Geneid", "Chr", "Start", "End", "Strand", "Length")
  sample_cols <- setdiff(colnames(dt), meta_cols)
  if (length(sample_cols) == 0) {
    stop("featureCounts matrix has no sample columns")
  }
  counts <- as.matrix(dt[, sample_cols, drop = FALSE])
  storage.mode(counts) <- "double"
  counts[is.na(counts)] <- 0
  gene_ids <- strip_version(as.character(dt$Geneid))
  if (anyDuplicated(gene_ids)) {
    dup <- unique(gene_ids[duplicated(gene_ids)])
    log_msg("WARN", "Duplicated gene IDs after version stripping, keeping first:",
            paste(head(dup, 5), collapse = ","))
    keep <- !duplicated(gene_ids)
    counts <- counts[keep, , drop = FALSE]
    gene_ids <- gene_ids[keep]
    lengths <- dt$Length[keep]
  } else {
    lengths <- dt$Length
  }
  length_kb <- as.numeric(lengths) / 1000
  rpk <- counts / length_kb
  col_totals <- colSums(rpk)
  tpm <- sweep(rpk, 2, col_totals, "/") * 1e6
  rownames(tpm) <- gene_ids
  colnames(tpm) <- extract_sample_name(sample_cols)
  log_msg("INFO", sprintf("Expression matrix: %d genes x %d samples (TPM)",
                          nrow(tpm), ncol(tpm)))
  tpm
}


#' Read a STRING gene edge list and build a sparse binary adjacency matrix.
#'
#' The edge list has columns gene1, gene2[, combined_score]; edges below
#' ``score_cutoff`` are dropped (no score column means every edge passes).
#' Pairs are canonicalised (a < b) and deduplicated before the symmetric
#' adjacency matrix is built.
read_network_adjacency <- function(network_path, score_cutoff) {
  dt <- data.table::fread(network_path, header = TRUE, data.table = TRUE)
  if (!all(c("gene1", "gene2") %in% colnames(dt))) {
    stop("network edge list must contain columns: gene1, gene2")
  }
  if ("combined_score" %in% colnames(dt)) {
    score <- as.numeric(dt$combined_score)
    dt <- dt[!is.na(score) & score >= score_cutoff]
  } else if (score_cutoff > 0) {
    log_msg("WARN", "Network has no combined_score column; ignoring score_cutoff")
  }
  g1 <- strip_version(as.character(dt$gene1))
  g2 <- strip_version(as.character(dt$gene2))
  edges <- data.table::data.table(
    a = ifelse(g1 < g2, g1, g2),
    b = ifelse(g1 < g2, g2, g1)
  )
  edges <- unique(edges[a != b])
  genes <- sort(unique(c(edges$a, edges$b)))
  idx <- match(edges$a, genes)
  jdx <- match(edges$b, genes)
  n <- length(genes)
  adj <- Matrix::sparseMatrix(
    i = c(idx, jdx), j = c(jdx, idx), x = 1,
    dims = c(n, n), dimnames = list(genes, genes))
  adj <- Matrix::drop0(adj)
  log_msg("INFO", sprintf("Network adjacency: %d genes, %d undirected edges",
                          n, nrow(edges)))
  adj
}


#' Largest connected component of the adjacency induced by expressed genes.
#'
#' Returns the adjacency and expression sub-matrices restricted to the genes
#' shared between the network and the sample's expressed genes, keeping only
#' the largest connected component (same contract as do_integrate_pin).
integrate_pin <- function(adj, exp_v) {
  common <- intersect(rownames(adj), names(exp_v))
  if (length(common) < 2) {
    return(list(a = NULL, e = NULL))
  }
  adj_sub <- adj[common, common, drop = FALSE]
  exp_sub <- exp_v[common]
  sm <- Matrix::summary(Matrix::drop0(adj_sub))
  if (nrow(sm) == 0) {
    return(list(a = NULL, e = NULL))
  }
  edges <- data.frame(from = common[sm$i], to = common[sm$j])
  g <- igraph::graph_from_data_frame(edges, directed = FALSE)
  comp <- igraph::components(g)
  main <- which.max(comp$csize)
  nodes <- common[comp$membership == main]
  if (length(nodes) < 2) {
    return(list(a = NULL, e = NULL))
  }
  list(a = adj_sub[nodes, nodes, drop = FALSE], e = exp_sub[nodes])
}


#' Mass-action transition matrix P_ij = A_ij E_j / sum_k A_ik E_k.
compute_stochastic_matrix <- function(exp_v, adj_m) {
  weighted <- adj_m %*% Matrix::Diagonal(x = exp_v)
  row_sums <- Matrix::rowSums(weighted)
  inv <- ifelse(row_sums == 0, 1, 1 / row_sums)
  Matrix::drop0(Matrix::Diagonal(x = inv) %*% weighted)
}


#' Maximum entropy rate log(lambda_max) of a connected adjacency matrix.
comp_max_sr <- function(adj_m) {
  n <- nrow(adj_m)
  ap_o <- igraph::arpack(
    function(x, extra = NULL) as.numeric(adj_m %*% x),
    options = list(n = n, nev = 1, which = "LA", maxiter = 10000),
    sym = TRUE
  )
  log(as.numeric(ap_o$values))
}


#' Signalling entropy rate SR = sum_i pi_i S_i (optionally / log(lambda_max)).
#'
#' The stochastic matrix rows P_ij = A_ij E_j / D_i (D_i = sum_k A_ik E_k)
#' satisfy detailed balance with pi_i propto E_i D_i, i.e.
#' pi_i P_ij = E_i A_ij E_j is symmetric in (i, j); this closed form gives the
#' exact stationary distribution of the connected component without iterative
#' eigensolving.  Local entropies S_i = -sum_j P_ij log P_ij in nats.
compute_sr <- function(exp_v, adj_m, normalize_max_sr = TRUE) {
  row_sums <- as.numeric(adj_m %*% exp_v)
  p_m <- compute_stochastic_matrix(exp_v, adj_m)
  log_pm <- p_m
  log_pm@x <- log(log_pm@x)
  s_v <- -Matrix::rowSums(p_m * log_pm, na.rm = TRUE)
  pi_v <- exp_v * row_sums
  pi_v <- pi_v / sum(pi_v)
  sr_val <- sum(pi_v * s_v)
  if (normalize_max_sr) {
    sr_val <- sr_val / comp_max_sr(adj_m)
  }
  sr_val
}


#' Score one sample: filter expressed genes, integrate network, compute SR.
score_sample <- function(sample_id, exp_mat, adj, min_expression,
                         normalize_max_sr) {
  exp_v <- exp_mat[, sample_id]
  keep <- which(!is.na(exp_v) & exp_v > min_expression)
  if (length(keep) < 2) {
    log_msg("WARN", paste("Sample", sample_id, "dropped: <2 genes above min-expression."))
    return(NA_real_)
  }
  sub_exp <- exp_v[keep]
  names(sub_exp) <- rownames(exp_mat)[keep]
  integrated <- integrate_pin(adj, sub_exp)
  if (is.null(integrated$a)) {
    log_msg("WARN", paste("Sample", sample_id, "dropped: network component <2 genes."))
    return(NA_real_)
  }
  log_msg("INFO", sprintf("Sample %s: %d expressed genes, LCC %d nodes",
                          sample_id, length(keep), nrow(integrated$a)))
  compute_sr(as.numeric(integrated$e), integrated$a,
             normalize_max_sr = normalize_max_sr)
}


#' Run the per-sample computation with a resumable per-sample result cache.
#'
#' Cache rows are keyed by sample and a fingerprint of the inputs, scoring
#' parameters and sample-expression columns; matching rows are reused unless
#' ``force_rerun`` is set.
compute_scores <- function(exp_mat, adj, sample_names, cache_path,
                           fingerprint_base, min_expression, normalize_max_sr,
                           threads, force_rerun) {
  cached <- list()
  if (!force_rerun && file.exists(cache_path)) {
    cache_dt <- tryCatch(
      data.table::fread(cache_path, header = TRUE, data.table = FALSE),
      error = function(e) NULL)
    if (!is.null(cache_dt) && nrow(cache_dt) > 0) {
      for (i in seq_len(nrow(cache_dt))) {
        cached[[as.character(cache_dt$sample[i])]] <- list(
          fingerprint = as.character(cache_dt$fingerprint[i]),
          value = as.numeric(cache_dt$value[i]))
      }
      log_msg("INFO", sprintf("Loaded %d cached sample scores", length(cached)))
    }
  }
  fingerprints <- vapply(sample_names, function(sid) {
    digest::digest(list(fingerprint_base, sid,
                        sum(exp_mat[, sid], na.rm = TRUE),
                        length(exp_mat[, sid])))
  }, character(1))
  results <- rep(NA_real_, length(sample_names))
  names(results) <- sample_names
  todo <- sample_names
  for (sid in sample_names) {
    hit <- cached[[sid]]
    if (!is.null(hit) && identical(hit$fingerprint, fingerprints[[sid]]) &&
        !force_rerun) {
      results[[sid]] <- hit$value
      todo <- setdiff(todo, sid)
    }
  }
  if (length(todo) > 0) {
    log_msg("INFO", sprintf("Scoring %d sample(s) (%d cached)",
                            length(todo), length(sample_names) - length(todo)))
    if (threads > 1) {
      future::plan(future::multicore, workers = threads)
      on.exit(future::plan(future::sequential), add = TRUE)
      options(future.globals.maxSize = 8 * 1024^3)
      vals <- future.apply::future_lapply(todo, function(sid) {
        score_sample(sid, exp_mat, adj, min_expression, normalize_max_sr)
      }, future.seed = TRUE)
    } else {
      vals <- lapply(todo, function(sid) {
        score_sample(sid, exp_mat, adj, min_expression, normalize_max_sr)
      })
    }
    names(vals) <- todo
    for (sid in todo) {
      results[[sid]] <- vals[[sid]]
      cached[[sid]] <- list(fingerprint = fingerprints[[sid]],
                            value = results[[sid]])
    }
  }
  if (!is.null(cache_path)) {
    cache_dt <- data.frame(
      sample = names(cached),
      fingerprint = vapply(cached, function(x) x$fingerprint, character(1)),
      value = vapply(cached, function(x) x$value, numeric(1)),
      stringsAsFactors = FALSE
    )
    cache_dt <- cache_dt[match(sample_names, cache_dt$sample), , drop = FALSE]
    cache_dt <- cache_dt[!is.na(cache_dt$sample), , drop = FALSE]
    tmp <- paste0(cache_path, ".tmp")
    utils::write.table(cache_dt, tmp, sep = "\t", quote = FALSE,
                       row.names = FALSE)
    file.rename(tmp, cache_path)
  }
  data.frame(SampleID = sample_names,
             SignallingEntropyRate = as.numeric(results[sample_names]),
             stringsAsFactors = FALSE)
}


#' Bar plot of signalling entropy rate per sample, one file per format.
plot_signalling_entropy <- function(entropy_df, out_base, formats, dpi) {
  plot_df <- entropy_df
  plot_df$SampleID <- factor(plot_df$SampleID,
                             levels = entropy_df$SampleID)
  p <- ggplot(plot_df, aes(x = SampleID,
                           y = SignallingEntropyRate)) +
    geom_col(fill = "steelblue") +
    theme_minimal() +
    theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust = 1)) +
    labs(title = "Signalling Entropy Rate per Sample",
         x = "Sample ID", y = "Signalling Entropy Rate")
  for (fmt in formats) {
    out <- sprintf("%s.%s", out_base, fmt)
    if (fmt == "svg") {
      ggsave(out, plot = p, width = 10, height = 6, dpi = dpi,
             device = grDevices::svg)
    } else {
      ggsave(out, plot = p, width = 10, height = 6, dpi = dpi)
    }
  }
}


#' Write a data.frame as TSV atomically.
write_tsv_atomic <- function(df, path) {
  tmp <- paste0(path, ".tmp")
  utils::write.table(df, tmp, sep = "\t", quote = FALSE, row.names = FALSE)
  file.rename(tmp, path)
}


parse_args <- function() {
  parser <- ArgumentParser(
    description = "Signalling entropy rate per sample from featureCounts + STRING")
  parser$add_argument("-c", "--counts", required = TRUE, type = "character",
                      help = "featureCounts count matrix TSV")
  parser$add_argument("-n", "--network", required = TRUE, type = "character",
                      help = "STRING gene edge list TSV(.gz): gene1, gene2[, combined_score]")
  parser$add_argument("-o", "--outdir", required = TRUE, type = "character",
                      help = "Output directory")
  parser$add_argument("--score-cutoff", dest = "score_cutoff",
                      type = "double", default = 0,
                      help = "Minimum STRING combined_score (default: 0)")
  parser$add_argument("--min-expression", dest = "min_expression",
                      type = "double", default = 1e-6,
                      help = "Per-sample expression floor (TPM) below which genes are dropped (default: 1e-6)")
  parser$add_argument("--no-normalize-max-sr", dest = "normalize_max_sr",
                      action = "store_false", default = TRUE,
                      help = "Return unnormalised SR instead of SR / log(lambda_max)")
  parser$add_argument("-t", "--threads", type = "integer", default = 1,
                      help = "Number of worker processes (default: 1)")
  parser$add_argument("-f", "--format", action = "append", dest = "formats",
                      type = "character", metavar = "FMT",
                      help = "Output image format (repeatable; default: png)")
  parser$add_argument("--dpi", type = "integer", default = 300,
                      help = "Raster resolution (default: 300)")
  parser$add_argument("-F", "--force-rerun", dest = "force_rerun",
                      action = "store_true", default = FALSE,
                      help = "Ignore cached per-sample scores and recompute")
  parser$parse_args()
}


main <- function() {
  args <- parse_args()
  formats <- if (is.null(args$formats)) "png" else unlist(args$formats)
  validate_formats(formats)
  dir.create(args$outdir, recursive = TRUE, showWarnings = FALSE)

  log_msg("INFO", "Counts:", args$counts)
  log_msg("INFO", "Network:", args$network)
  log_msg("INFO", "Outdir:", args$outdir)
  log_msg("INFO", "score_cutoff:", args$score_cutoff,
          "min_expression:", args$min_expression,
          "normalize_max_sr:", args$normalize_max_sr,
          "threads:", args$threads)

  exp_mat <- read_counts_tpm(args$counts)
  adj <- read_network_adjacency(args$network, args$score_cutoff)

  counts_stat <- file.info(args$counts)
  network_stat <- file.info(args$network)
  fingerprint_base <- list(
    counts_size = counts_stat$size, counts_mtime = as.numeric(counts_stat$mtime),
    network_size = network_stat$size, network_mtime = as.numeric(network_stat$mtime),
    score_cutoff = args$score_cutoff,
    min_expression = args$min_expression,
    normalize_max_sr = args$normalize_max_sr)
  cache_path <- file.path(args$outdir, ".signalling_entropy_cache.tsv")

  entropy_df <- compute_scores(
    exp_mat = exp_mat, adj = adj, sample_names = colnames(exp_mat),
    cache_path = cache_path, fingerprint_base = fingerprint_base,
    min_expression = args$min_expression,
    normalize_max_sr = args$normalize_max_sr,
    threads = args$threads, force_rerun = args$force_rerun)

  tsv_path <- file.path(args$outdir, "signalling_entropy.tsv")
  write_tsv_atomic(entropy_df, tsv_path)
  log_msg("INFO", "Wrote", tsv_path)

  plot_signalling_entropy(entropy_df,
                          file.path(args$outdir, "signalling_entropy"),
                          formats, args$dpi)
  log_msg("INFO", "Signalling entropy completed.")
}


if (sys.nframe() == 0L) {
  main()
}
