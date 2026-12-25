#!/usr/bin/env Rscript
# Score homologous recombination deficiency (HRD-LOH, telomeric allelic
# imbalance, LST, HRD-sum) from one sequenza binned .seqz.gz file with
# scarHRD and write a single canonical TSV row.
#
# The wrapper exists so the pipeline engine (bin/hrd.py) gets a fixed output
# schema (snake_case columns, ploidy/cellularity merged from the _info_seg.txt
# side file) instead of scarHRD's own column names and file naming.
#
# Usage:
#   Rscript run_scarhrd.r --seqz sample.seqz.gz --reference mouse \
#       --sample TLSCS-1 --out TLSCS-1_hrd.tsv [--min-loh-mb 15] \
#       [--chr-in-names true] [--tmpdir DIR]

suppressPackageStartupMessages(library(scarHRD))

log_line <- function(level, message) {
  cat(sprintf("%s | %s | HRD | %s\n",
              format(Sys.time(), "%Y-%m-%d %H:%M:%S"), level, message))
}

parse_args <- function(args) {
  params <- list(
    seqz = NULL,
    reference = NULL,
    sample = NULL,
    out = NULL,
    min_loh_mb = 15,
    chr_in_names = "true",
    tmpdir = NULL
  )
  i <- 1
  while (i <= length(args)) {
    key <- args[i]
    if (key %in% c("--seqz", "--reference", "--sample", "--out",
                   "--min-loh-mb", "--chr-in-names", "--tmpdir")) {
      if (i == length(args)) stop(paste("Missing value for argument:", key))
      value <- args[i + 1]
      name <- sub("^--", "", key)
      name <- gsub("-", "_", name)
      params[[name]] <- value
      i <- i + 2
    } else {
      stop(paste("Unknown argument:", key))
    }
  }
  for (required in c("seqz", "reference", "sample", "out")) {
    if (is.null(params[[required]])) {
      stop(paste("Missing required argument: --", sub("_", "-", required), sep = ""))
    }
  }
  if (!(params$reference %in% c("grch38", "grch37", "mouse"))) {
    stop(paste("Unsupported --reference:", params$reference,
               "(valid: grch38, grch37, mouse)"))
  }
  params$min_loh_mb <- as.numeric(params$min_loh_mb)
  params$chr_in_names <- tolower(params$chr_in_names) %in% c("true", "1", "yes")
  params
}

prepare_mouse_chrominfo <- function() {
  ns <- asNamespace("scarHRD")
  chrominfo <- get("chrominfo_mouse", envir = ns)
  if (identical(class(chrominfo), "data.frame") &&
      identical(rownames(chrominfo), as.character(chrominfo$chrom))) {
    return(invisible(NULL))
  }
  chrominfo <- as.data.frame(chrominfo)
  rownames(chrominfo) <- as.character(chrominfo$chrom)
  unlockBinding("chrominfo_mouse", ns)
  assign("chrominfo_mouse", chrominfo, envir = ns)
  lockBinding("chrominfo_mouse", ns)
  invisible(NULL)
}

read_info_seg <- function(tmpdir) {
  info_files <- list.files(tmpdir, pattern = "_info_seg\\.txt$", full.names = TRUE)
  if (length(info_files) == 0) {
    return(NULL)
  }
  read.delim(info_files[1], check.names = FALSE, stringsAsFactors = FALSE)
}

score_pair <- function(params) {
  tmpdir <- params$tmpdir
  if (is.null(tmpdir)) {
    tmpdir <- tempfile("scarhrd_")
  }
  dir.create(tmpdir, recursive = TRUE, showWarnings = FALSE)
  options(readr.edition = 1L)
  if (params$reference == "mouse") {
    prepare_mouse_chrominfo()
  }
  log_line("INFO", paste("scar_score input:", params$seqz,
                         "reference:", params$reference))
  res <- scarHRD::scar_score(
    params$seqz,
    reference = params$reference,
    seqz = TRUE,
    chr.in.names = params$chr_in_names,
    sizelimitLOH = params$min_loh_mb * 1e6,
    outputdir = tmpdir
  )
  info <- read_info_seg(tmpdir)
  value <- function(name) {
    if (name %in% colnames(res)) as.numeric(res[1, name]) else NA_real_
  }
  info_value <- function(name) {
    if (!is.null(info) && name %in% colnames(info)) as.numeric(info[1, name]) else NA_real_
  }
  data.frame(
    sample = params$sample,
    hrd_loh = value("HRD"),
    telomeric_ai = value("Telomeric AI"),
    lst = value("LST"),
    hrd_sum = value("HRD-sum"),
    ploidy = info_value("ploidy"),
    cellularity = info_value("cellularity"),
    avg_depth_ratio = info_value("avg.depth.ratio"),
    stringsAsFactors = FALSE
  )
}

main <- function() {
  params <- parse_args(commandArgs(trailingOnly = TRUE))
  out_dir <- dirname(params$out)
  if (!dir.exists(out_dir)) {
    dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  }
  log_line("INFO", paste("Start scarHRD for sample", params$sample,
                         "at", format(Sys.time(), "%Y%m%d_%H%M%S")))
  row <- score_pair(params)
  write.table(row, file = params$out, sep = "\t", quote = FALSE,
              row.names = FALSE, col.names = TRUE)
  log_line("INFO", paste("Wrote", params$out))
  log_line("INFO", paste("Finished scarHRD for sample", params$sample,
                         "at", format(Sys.time(), "%Y%m%d_%H%M%S")))
}

main()
