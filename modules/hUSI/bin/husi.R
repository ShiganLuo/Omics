#!/usr/bin/env Rscript
## hUSI (senescence OCLR index) score and sensitivity class per sample.
##
## Scores each sample's TPM expression profile by the Spearman correlation
## between the OCLR-learned senescence feature weights (SenOCLR$w, 13346 gene
## symbols) and the sample's TPM values over the shared genes, then assigns a
## binary sensitivity class either by the SSE-minimising threshold (SSE) or by
## Gaussian mixture clustering (GMM).  Functions are adapted verbatim from
## workflow/genome-stability/index/hUSI/hUSI.R (current working-tree version:
## raw Spearman correlation, no min-max rescaling); the module copy is
## self-contained.
##
## Usage:
##   Rscript husi.R \
##       -c GRCm39_featureCounts.tsv \
##       -g /data/16T/Database/Reference/mouse/GENCODE/GRCm39/geneIDAnnotation.csv \
##       -r SenOCLR_features.rdata \
##       -o outdir -m SSE --format png --format pdf

suppressPackageStartupMessages({
  library(argparse)
  library(data.table)
  library(mclust)
  library(dplyr)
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
extract_sample_name <- function(cols) {
  base <- basename(cols)
  out <- sub("\\.[^.]+$", "", base)
  aligned <- grepl("\\.Aligned", base)
  out[aligned] <- sub("(.*?)\\.Aligned.*", "\\1", base[aligned])
  out
}


#' Read a gene_id -> gene_name map TSV (GENCODE geneIDAnnotation layout).
read_gene_map <- function(path) {
  dt <- data.table::fread(path, header = TRUE, data.table = FALSE)
  if (all(c("gene_id", "gene_name") %in% colnames(dt))) {
    ids <- as.character(dt$gene_id)
    names_vec <- as.character(dt$gene_name)
  } else {
    if (ncol(dt) < 2) {
      stop("gene map must have at least two columns: gene_id, gene_name")
    }
    ids <- as.character(dt[[1]])
    names_vec <- as.character(dt[[2]])
  }
  keep <- !is.na(ids) & !is.na(names_vec) & nzchar(names_vec)
  stats::setNames(names_vec[keep], ids[keep])
}


#' Read a featureCounts TSV, compute TPM and aggregate to gene symbols.
#'
#' TPM_i = (C_i / L_i) / sum_j (C_j / L_j) * 1e6 (L_i in kb from featureCounts
#' ``Length`` bp).  Ensembl gene IDs are mapped to gene symbols with the gene
#' map (versioned ID first, stripped ID as fallback); unmapped rows are
#' dropped and rows sharing a symbol are summed.
read_counts_symbol_tpm <- function(counts_path, gene_map_path) {
  first <- readLines(counts_path, n = 1)
  skip <- if (startsWith(first, "#")) 1 else 0
  dt <- data.table::fread(counts_path, skip = skip, header = TRUE,
                          data.table = FALSE)
  if (!all(c("Geneid", "Length") %in% colnames(dt))) {
    stop("featureCounts matrix must contain columns Geneid, Length")
  }
  meta_cols <- c("Geneid", "Chr", "Start", "End", "Strand", "Length")
  sample_cols <- setdiff(colnames(dt), meta_cols)
  if (length(sample_cols) == 0) {
    stop("featureCounts matrix has no sample columns")
  }
  counts <- as.matrix(dt[, sample_cols, drop = FALSE])
  storage.mode(counts) <- "double"
  counts[is.na(counts)] <- 0
  length_kb <- as.numeric(dt$Length) / 1000
  rpk <- counts / length_kb
  tpm <- sweep(rpk, 2, colSums(rpk), "/") * 1e6
  gene_ids <- as.character(dt$Geneid)

  gene_map <- read_gene_map(gene_map_path)
  symbols <- unname(gene_map[gene_ids])
  missing_idx <- which(is.na(symbols))
  if (length(missing_idx) > 0) {
    symbols[missing_idx] <- unname(gene_map[strip_version(gene_ids[missing_idx])])
  }
  mapped <- !is.na(symbols)
  log_msg("INFO", sprintf("Gene map: %d/%d featureCounts rows mapped to symbols",
                          sum(mapped), length(mapped)))
  tpm <- tpm[mapped, , drop = FALSE]
  symbols <- symbols[mapped]

  if (anyDuplicated(symbols)) {
    summed <- rowsum(tpm, group = symbols, reorder = TRUE)
    tpm <- summed
  } else {
    rownames(tpm) <- symbols
  }
  colnames(tpm) <- extract_sample_name(sample_cols)
  log_msg("INFO", sprintf("Expression matrix: %d gene symbols x %d samples (TPM)",
                          nrow(tpm), ncol(tpm)))
  tpm
}


#' Load the OCLR senescence feature weights named vector from the RData file.
load_features <- function(path) {
  env <- new.env(parent = emptyenv())
  load(path, envir = env)
  if (!exists("SenOCLR", envir = env, inherits = FALSE)) {
    stop("features RData must define an object named 'SenOCLR'")
  }
  feats <- env$SenOCLR
  if (is.null(feats$w) || is.null(names(feats$w))) {
    stop("SenOCLR must contain a named numeric vector 'w'")
  }
  feats$w
}


#' Compute hUSI scores per sample: Spearman correlation to SenOCLR weights.
#'
#' Feature and expression gene symbols are matched case-insensitively
#' (upper-cased): the SenOCLR OCLR weights use human upper-case symbols, while
#' mouse GTF gene names are title-cased, so mouse and human profiles both map
#' onto the same symbol vocabulary.
#'
#' @param profile Numeric matrix with gene symbols in rownames, samples in columns.
#' @param weights Named numeric vector of OCLR feature weights.
#' @return List with ``scores`` (named numeric vector of hUSI scores per
#'   sample) and ``n_genes`` (number of matched feature genes).
cal_hUSI <- function(profile, weights) {
  upper_profile <- toupper(rownames(profile))
  keep_profile <- !duplicated(upper_profile)
  profile <- profile[keep_profile, , drop = FALSE]
  upper_profile <- upper_profile[keep_profile]
  upper_weights <- toupper(names(weights))
  keep_weights <- !duplicated(upper_weights)
  names(weights) <- upper_weights
  weights <- weights[keep_weights]
  genes <- intersect(names(weights), upper_profile)
  if (length(genes) < 3) {
    stop(sprintf("Only %d SenOCLR feature genes found in the expression matrix",
                 length(genes)))
  }
  w <- weights[genes]
  mat <- profile[match(genes, upper_profile), , drop = FALSE] %>% as.matrix()
  scores <- apply(mat, 2, function(s) stats::cor(w, s, method = "spearman"))
  names(scores) <- colnames(mat)
  list(scores = scores, n_genes = length(genes))
}


#' Split samples into sensitivity classes by SSE-minimising threshold.
#'
#' @param scores Named numeric vector of hUSI scores.
#' @return Named integer vector (0 = score <= threshold, 1 = above).
SSE_hUSI <- function(scores) {
  if (is.null(names(scores))) {
    stop("hUSI scores must be a named vector")
  }
  th <- NA
  min_sse <- NA
  for (i in scores) {
    low <- scores[scores <= i]
    high <- scores[scores > i]
    sse <- sum((low - mean(low))^2) + sum((high - mean(high))^2)
    if (is.na(th) && is.na(min_sse)) {
      th <- i
      min_sse <- sse
    } else if (sse < min_sse) {
      th <- i
      min_sse <- sse
    }
  }
  senclass <- ifelse(scores <= th, 0, 1)
  names(senclass) <- names(scores)
  attr(senclass, "threshold") <- th
  senclass
}


#' Split samples by Gaussian mixture clustering on hUSI scores.
#'
#' @param scores Named numeric vector of hUSI scores.
#' @return Named integer vector assigning classes in increasing mean order.
GMM_hUSI <- function(scores) {
  set.seed(123)
  if (is.null(names(scores))) {
    stop("hUSI scores must be a named vector")
  }
  model <- scores %>% Mclust()
  mean_vec <- sort(model$parameters$mean)
  ord_scores <- sort(scores)
  senclass <- integer(0)
  for (i in seq_along(mean_vec)) {
    class_labels <- ifelse(ord_scores < mean_vec[i], i, i + 1)
    names(class_labels) <- names(ord_scores)
    if (i == length(mean_vec)) {
      senclass <- c(senclass, class_labels)
    } else {
      senclass <- c(senclass, class_labels[class_labels == i])
    }
    ord_scores <- ord_scores[class_labels != i]
  }
  senclass[names(scores)]
}


#' Draw the original sized bar plot of hUSI scores for one device format.
#'
#' Device width grows with sample count, height with the longest sample label;
#' raster size in millimetres at ``dpi``; vector size converted to inches.
draw_bar_dev <- function(vec, out_path, fmt, dpi,
                         base_width_mm = 150, base_height_mm = 120,
                         width_per_sample = 20, height_per_label = 4,
                         xlab_line = 3) {
  n <- length(vec)
  labels <- names(vec)
  max_label_len <- ifelse(length(labels) > 0, max(nchar(labels)), 5)
  width_mm <- max(base_width_mm, width_per_sample * n)
  height_mm <- max(base_height_mm, 80 + height_per_label * max_label_len)
  open_device(fmt, out_path, width_mm, height_mm, dpi)
  bottom_mar <- max(5, 2 + max_label_len * 0.3)
  op <- par(mar = c(bottom_mar, 4, 2, 1))
  on.exit({par(op); grDevices::dev.off()}, add = TRUE)
  colors <- grDevices::rainbow(max(3, n))[seq_len(n)]
  barplot(vec, col = colors, xlab = "", ylab = "hUSI", cex.lab = 1.1,
          border = NA, las = 1, cex.names = min(0.9, 10 / max_label_len))
  mtext("sample", side = 1, line = xlab_line, cex = 0.9)
}


#' Open the right R graphics device for a format and pre-sized canvas.
open_device <- function(fmt, out_path, width_mm, height_mm, dpi) {
  width_in <- width_mm / 25.4
  height_in <- height_mm / 25.4
  if (fmt %in% c("png", "jpg", "jpeg", "tif", "tiff")) {
    fun <- switch(fmt,
                  png = grDevices::png, jpg = grDevices::jpeg,
                  jpeg = grDevices::jpeg, tif = grDevices::tiff,
                  tiff = grDevices::tiff)
    fun(filename = out_path, width = width_mm, height = height_mm,
        units = "mm", res = dpi)
    return(invisible(NULL))
  }
  if (fmt == "pdf") {
    grDevices::pdf(out_path, width = width_in, height = height_in)
  } else if (fmt == "svg") {
    grDevices::svg(out_path, width = width_in, height = height_in)
  } else if (fmt %in% c("ps", "eps")) {
    grDevices::postscript(out_path, width = width_in, height = height_in,
                          onefile = FALSE, horizontal = FALSE,
                          paper = "special")
  } else {
    stop(sprintf("Unsupported device format: %s", fmt))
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
    description = "hUSI score and sensitivity class per sample from featureCounts + SenOCLR features")
  parser$add_argument("-c", "--counts", required = TRUE, type = "character",
                      help = "featureCounts count matrix TSV")
  parser$add_argument("-g", "--gene-map", dest = "gene_map", required = TRUE,
                      type = "character",
                      help = "gene_id -> gene_name TSV (e.g. geneIDAnnotation.csv)")
  parser$add_argument("-r", "--features-rdata", dest = "features_rdata",
                      required = TRUE, type = "character",
                      help = "SenOCLR features RData file")
  parser$add_argument("-o", "--outdir", required = TRUE, type = "character",
                      help = "Output directory")
  parser$add_argument("-m", "--method", default = "SSE", type = "character",
                      choices = c("SSE", "GMM"),
                      help = "Sensitivity classification method (default: SSE)")
  parser$add_argument("-f", "--format", action = "append", dest = "formats",
                      type = "character", metavar = "FMT",
                      help = "Output image format (repeatable; default: png)")
  parser$add_argument("--dpi", type = "integer", default = 300,
                      help = "Raster resolution (default: 300)")
  parser$parse_args()
}


main <- function() {
  args <- parse_args()
  formats <- if (is.null(args$formats)) "png" else unlist(args$formats)
  validate_formats(formats)
  dir.create(args$outdir, recursive = TRUE, showWarnings = FALSE)

  log_msg("INFO", "Counts:", args$counts)
  log_msg("INFO", "Gene map:", args$gene_map)
  log_msg("INFO", "Features:", args$features_rdata)
  log_msg("INFO", "Method:", args$method)

  profile <- read_counts_symbol_tpm(args$counts, args$gene_map)
  weights <- load_features(args$features_rdata)
  husi_res <- cal_hUSI(profile, weights)
  scores <- husi_res$scores
  log_msg("INFO", sprintf("Scored %d samples on %d feature genes",
                          length(scores), husi_res$n_genes))

  if (args$method == "SSE") {
    senclass <- SSE_hUSI(scores)
    log_msg("INFO", "SSE threshold:", attr(senclass, "threshold"))
  } else {
    senclass <- GMM_hUSI(scores)
  }

  out_df <- data.frame(
    SampleID = names(scores),
    hUSI = as.numeric(scores),
    senclass = as.integer(senclass[names(scores)]),
    stringsAsFactors = FALSE)
  tsv_path <- file.path(args$outdir, "hUSI_scores.tsv")
  write_tsv_atomic(out_df, tsv_path)
  log_msg("INFO", "Wrote", tsv_path)

  out_base <- file.path(args$outdir, "hUSI_scores_barplot")
  for (fmt in formats) {
    draw_bar_dev(scores, sprintf("%s.%s", out_base, fmt), fmt, args$dpi)
  }
  log_msg("INFO", "hUSI completed.")
}


if (sys.nframe() == 0L) {
  main()
}
