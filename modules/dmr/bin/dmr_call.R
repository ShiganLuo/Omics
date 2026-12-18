#!/usr/bin/env Rscript
#' DMC/DMR calling for one contrast from Bismark coverage files.
#'
#' Engines: DSS (default; beta-binomial + empirical Bayes, DSS.single when a
#' group has no replicates) or methylKit (logistic regression / Fisher exact,
#' SLIM or BH correction, optional tiling DMR). Group mean methylation
#' fractions are computed from the coverage tables directly, engine-agnostic.
#' Figures (volcano, DMR summary) plot significant rows only; when nothing is
#' significant the figure files are still written (the DAG requires them) but
#' carry an explicit "no significant results" panel instead of data.
suppressPackageStartupMessages({
  library(optparse)
})

supported_formats <- c("png", "pdf", "svg", "ps", "tiff", "bmp", "jpeg")

parse_args <- function() {
  option_list <- list(
    make_option("--contrast", type = "character"),
    make_option("--control-samples", type = "character"),
    make_option("--experimental-samples", type = "character"),
    make_option("--control-group", type = "character"),
    make_option("--experimental-group", type = "character"),
    make_option("--control-cov-files", type = "character"),
    make_option("--experimental-cov-files", type = "character"),
    make_option("--outdir", type = "character"),
    make_option("--engine", type = "character", default = "dss"),
    make_option("--min-cov", type = "integer", default = 10L),
    make_option("--padj-cut", type = "double", default = 0.05),
    make_option("--dss-minlen", type = "integer", default = 100L),
    make_option("--dss-mincpg", type = "integer", default = 3L),
    make_option("--dss-pct-sig", type = "double", default = 0.8),
    make_option("--methylkit-correction", type = "character", default = "SLIM"),
    make_option("--methylkit-tiling", type = "character", default = "false"),
    make_option("--formats", type = "character", default = "png"),
    make_option("--dpi", type = "integer", default = 300L)
  )
  opts <- optparse::parse_args(OptionParser(option_list = option_list))
  if (is.null(opts$contrast) || is.null(opts$outdir)) {
    stop("--contrast and --outdir are required")
  }
  opts
}

split_list <- function(value) {
  if (is.null(value) || !nzchar(value)) character(0) else strsplit(value, ",", fixed = TRUE)[[1]]
}

read_cov <- function(path, min_cov) {
  tbl <- utils::read.table(
    gzfile(path), sep = "\t", header = FALSE, comment.char = "",
    colClasses = c("character", "integer", "integer", "numeric", "integer", "integer"))
  names(tbl) <- c("chr", "pos", "end", "pct", "meth", "unmeth")
  tbl <- tbl[(tbl$meth + tbl$unmeth) >= min_cov, c("chr", "pos", "meth", "unmeth")]
  tbl
}

group_table <- function(files, min_cov) {
  collapse_pair <- function(left, right) {
    merged <- merge(left, right, by = c("chr", "pos"), all = TRUE,
                    suffixes = c(".a", ".b"))
    meth_cols <- grep("^meth\\.", names(merged), value = TRUE)
    unmeth_cols <- grep("^unmeth\\.", names(merged), value = TRUE)
    merged$meth <- rowSums(merged[, meth_cols, drop = FALSE], na.rm = TRUE)
    merged$unmeth <- rowSums(merged[, unmeth_cols, drop = FALSE], na.rm = TRUE)
    merged[, c("chr", "pos", "meth", "unmeth")]
  }
  summed <- NULL
  for (path in files) {
    tbl <- read_cov(path, min_cov)
    summed <- if (is.null(summed)) tbl else collapse_pair(summed, tbl)
  }
  summed$frac <- summed$meth / (summed$meth + summed$unmeth)
  summed[order(summed$chr, summed$pos), ]
}

dss_dmc <- function(opts, ctrl_files, exp_files) {
  suppressPackageStartupMessages({
    library(bsseq)
    library(DSS)
  })
  files <- c(ctrl_files, exp_files)
  sample_data <- data.frame(
    group = factor(c(rep("control", length(ctrl_files)), rep("experimental", length(exp_files))),
                   levels = c("control", "experimental")))
  rownames(sample_data) <- c(
    paste0("ctrl", seq_along(ctrl_files)), paste0("exp", seq_along(exp_files)))
  bs_obj <- bsseq::read.bismark(
    files = files, colData = sample_data, rmZeroCov = FALSE, strandCollapse = FALSE)
  group1 <- which(sample_data$group == "control")
  group2 <- which(sample_data$group == "experimental")
  dml_test <- DSS::DMLtest(bs_obj, group1 = group1, group2 = group2, smoothing = FALSE)
  dmrs <- DSS::callDMR(
    dml_test, p.threshold = opts$`padj-cut`,
    minlen = opts$`dss-minlen`, minCG = opts$`dss-mincpg`, pct.sig = opts$`dss-pct-sig`)
  list(dml_test = dml_test, dmrs = dmrs)
}

methylkit_dmc <- function(opts, ctrl_files, exp_files, ctrl_ids, exp_ids) {
  suppressPackageStartupMessages(library(methylKit))
  files <- c(ctrl_files, exp_files)
  ids <- c(ctrl_ids, exp_ids)
  treatment <- c(rep(0L, length(ctrl_files)), rep(1L, length(exp_files)))
  db_dir <- file.path(opts$outdir, "methylkit_db")
  dir.create(db_dir, recursive = TRUE, showWarnings = FALSE)
  obj <- methylKit::methRead(
    location = as.list(files), sample.id = as.list(ids), assembly = "bisulfite",
    treatment = treatment, pipeline = "bismarkCoverage", header = FALSE, skip = 0,
    context = "CpG", resolution = "base", dbdir = db_dir, mincov = opts$`min-cov`)
  obj <- methylKit::filterByCoverage(obj, lo.count = opts$`min-cov`, hi.count = 999L)
  obj <- methylKit::unite(obj, destrand = FALSE)
  if (identical(opts$`methylkit-tiling`, "true")) {
    obj <- methylKit::tileMethylCounts(obj, win.size = 1000L, step.size = 1000L)
  }
  slim_flag <- grepl("slim", opts$`methylkit-correction`, ignore.case = TRUE)
  diff_obj <- methylKit::calculateDiffMeth(obj, slim = slim_flag)
  sig <- methylKit::getMethylDiff(diff_obj, qvalue = opts$`padj-cut`, difference = 25)
  list(diff_obj = diff_obj, sig = sig, tiled = identical(opts$`methylkit-tiling`, "true"))
}

build_dmc_table <- function(dss_res, mk_res, ctrl_tab, exp_tab, engine) {
  merged <- merge(ctrl_tab, exp_tab, by = c("chr", "pos"), suffixes = c("_ctrl", "_exp"))
  if (engine == "dss") {
    dml <- dss_res$dml_test
    fdr_col <- if (!is.null(dml$fdr)) dml$fdr else rep(NA_real_, nrow(dml))
    stats <- data.frame(
      chr = dml$chr, pos = dml$pos, pvalue = dml$pval, padj = fdr_col)
    out <- merge(merged, stats, by = c("chr", "pos"))
  } else {
    stats <- as.data.frame(methylKit::getData(mk_res$diff_obj))
    stats$pos <- stats$start
    keep <- intersect(c("chr", "pos", "pvalue", "qvalue"), names(stats))
    out <- merge(merged, stats[, keep], by = c("chr", "pos"))
    if ("qvalue" %in% names(out)) names(out)[names(out) == "qvalue"] <- "padj"
    else out$padj <- NA_real_
  }
  out$diff <- out$frac_ctrl - out$frac_exp
  out[, c("chr", "pos", "frac_ctrl", "frac_exp", "diff", "pvalue", "padj")]
}

build_dmr_table <- function(dss_res, mk_res, engine) {
  if (engine == "dss") {
    tbl <- as.data.frame(dss_res$dmrs)
    if (nrow(tbl) == 0) return(tbl)
    tbl[, c("chr", "start", "end", "nCG", "areaStat", "diff")]
  } else {
    tbl <- as.data.frame(mk_res$sig)
    if (nrow(tbl) == 0) return(tbl)
    tbl[, c("chr", "start", "end", "pvalue", "qvalue", "meth.diff")]
  }
}

open_device <- function(fmt, file, width, height, dpi) {
  if (!(fmt %in% supported_formats)) {
    stop("unsupported figure format '", fmt, "'; supported: ",
         paste(supported_formats, collapse = ", "))
  }
  if (fmt == "png") grDevices::png(file, width = width, height = height, units = "px", res = dpi)
  else if (fmt == "pdf") grDevices::pdf(file, width = width / 72, height = height / 72)
  else if (fmt == "svg") grDevices::svg(file, width = width / 72, height = height / 72)
  else if (fmt == "ps") grDevices::postscript(file, width = width / 72, height = height / 72)
  else if (fmt == "tiff") grDevices::tiff(file, width = width, height = height, units = "px", res = dpi, compression = "lzw")
  else if (fmt == "bmp") grDevices::bmp(file, width = width, height = height, units = "px", res = dpi)
  else grDevices::jpeg(file, width = width, height = height, units = "px", res = dpi, quality = 95)
}

save_plot <- function(plot_fn, prefix, formats, dpi, width = 1600, height = 1400) {
  for (fmt in formats) {
    file <- paste0(prefix, ".", fmt)
    open_device(fmt, file, width, height, dpi)
    plot_fn()
    grDevices::dev.off()
  }
}

empty_panel <- function(title, detail) {
  graphics::plot.new()
  graphics::title(main = title, cex.main = 1.1)
  graphics::legend("center", legend = detail, bty = "n", cex = 1.0)
}

volcano_plot_fn <- function(dmc, padj_cut, contrast) {
  function() {
    sig <- dmc[!is.na(dmc$padj) & dmc$padj < padj_cut, ]
    sig <- sig[is.finite(sig$diff) & is.finite(sig$pvalue), ]
    if (nrow(sig) == 0) {
      empty_panel(paste(contrast, "volcano"),
                  paste0("no significant DMCs at padj < ", padj_cut))
      return(invisible(NULL))
    }
    graphics::plot(
      sig$diff, -log10(sig$pvalue),
      xlab = "methylation difference (control - experimental)",
      ylab = "-log10(p-value)",
      main = paste(contrast, "significant DMCs"),
      col = ifelse(sig$diff > 0, "#d73027", "#4575b4"), pch = 16, cex = 0.7)
    graphics::abline(v = 0, lty = 2, col = "grey50")
  }
}

dmr_summary_plot_fn <- function(dmr, engine, contrast) {
  function() {
    if (nrow(dmr) == 0) {
      empty_panel(paste(contrast, "DMR summary"), "no significant DMRs")
      return(invisible(NULL))
    }
    diff_col <- if (engine == "dss") "diff" else "meth.diff"
    if (!any(is.finite(dmr[[diff_col]]))) dmr[[diff_col]] <- 0
    direction <- ifelse(dmr[[diff_col]] > 0, "hypo in experimental", "hyper in experimental")
    counts <- table(factor(direction, levels = c("hyper in experimental", "hypo in experimental")))
    graphics::barplot(
      counts, beside = TRUE, col = c("#4575b4", "#d73027"),
      main = paste(contrast, "significant DMRs"),
      ylab = "DMR count", cex.names = 0.9)
    graphics::legend("topright", legend = paste0(names(counts), ": ", as.integer(counts)),
                     bty = "n", cex = 0.9)
  }
}

main <- function() {
  opts <- parse_args()
  ctrl_ids <- split_list(opts$`control-samples`)
  exp_ids <- split_list(opts$`experimental-samples`)
  ctrl_files <- split_list(opts$`control-cov-files`)
  exp_files <- split_list(opts$`experimental-cov-files`)
  formats <- split_list(opts$formats)
  if (length(ctrl_files) != length(ctrl_ids) || length(exp_files) != length(exp_ids)) {
    stop("sample ids and cov file counts differ per group")
  }

  dss_res <- NULL
  mk_res <- NULL
  engine <- opts$engine
  if (engine == "dss" && (length(ctrl_files) < 2 || length(exp_files) < 2)) {
    message("DSS needs >=2 replicates per group; falling back to methylKit ",
            "(Fisher exact) for this contrast")
    engine <- "methylkit"
  }
  if (engine == "dss") {
    dss_res <- dss_dmc(opts, ctrl_files, exp_files)
  } else if (engine == "methylkit") {
    mk_res <- methylkit_dmc(opts, ctrl_files, exp_files, ctrl_ids, exp_ids)
  } else {
    stop("unsupported engine: ", opts$engine, " (dss or methylkit)")
  }

  ctrl_tab <- group_table(ctrl_files, opts$`min-cov`)
  exp_tab <- group_table(exp_files, opts$`min-cov`)
  dmc <- build_dmc_table(dss_res, mk_res, ctrl_tab, exp_tab, opts$engine)
  dmr <- build_dmr_table(dss_res, mk_res, opts$engine)

  write_dmc <- function() utils::write.table(
    dmc, file.path(opts$outdir, "dmc.tsv"), sep = "\t",
    quote = FALSE, row.names = FALSE, na = "NA")
  write_dmr <- function() utils::write.table(
    dmr, file.path(opts$outdir, "dmr.tsv"), sep = "\t",
    quote = FALSE, row.names = FALSE, na = "NA")
  write_dmc()
  write_dmr()

  if (nrow(dmc[!is.na(dmc$padj) & dmc$padj < opts$`padj-cut`, ]) == 0) {
    message("no significant DMCs at padj < ", opts$`padj-cut`,
            "; figures carry a no-results panel")
  }
  save_plot(volcano_plot_fn(dmc, opts$`padj-cut`, opts$contrast),
            file.path(opts$outdir, paste0(opts$contrast, ".volcano")), formats, opts$dpi)
  save_plot(dmr_summary_plot_fn(dmr, opts$engine, opts$contrast),
            file.path(opts$outdir, paste0(opts$contrast, ".dmr_summary")), formats, opts$dpi)
  invisible(NULL)
}

main()
