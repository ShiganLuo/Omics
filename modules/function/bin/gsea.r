#!/usr/bin/env Rscript

## =========================
## Libraries
## =========================
suppressPackageStartupMessages({
  library(ggplot2)
  library(dplyr)
  library(fgsea)
  library(argparse)
  library(tibble)
  library(stringr)
  library(data.table)
})

## =========================
## Unified logger
## =========================
log_msg <- function(level = c("INFO","WARN","ERROR"), ..., quit = FALSE) {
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

## Fail fast on unsupported formats, listing what ggsave can write.
validate_formats <- function(formats) {
  bad <- setdiff(formats, VALID_FORMATS)
  if (length(bad) > 0) {
    stop(sprintf("Unsupported image format(s): %s; valid: %s",
                 paste(bad, collapse = ", "),
                 paste(VALID_FORMATS, collapse = ", ")))
  }
  invisible(formats)
}

## Sanitize a gene-set name for use as a file name ("Interferon alpha/beta
## signaling" must not split the output path). Quote characters are dropped
## (same convention as the .smk path_set token generator).
sanitize_filename <- function(x) gsub("[/\\\\:*?<>| ]", "_", gsub("['\"]", "", x))

## Wrap pathway tick labels for display: greedy line packing at "_" / " "
## boundaries, separators stay at line ends; names without separators are
## kept whole. Display only — the source tables keep the full names.
wrap_pathway <- function(x, width = 40) {
  vapply(x, function(s) {
    toks <- strsplit(s, "(?<=[_ ])", perl = TRUE)[[1]]
    if (length(toks) <= 1) return(s)
    lines <- character(0)
    cur <- ""
    for (tk in toks) {
      if (cur != "" && nchar(paste0(cur, tk)) > width) {
        lines <- c(lines, cur)
        cur <- tk
      } else {
        cur <- paste0(cur, tk)
      }
    }
    paste(c(lines, cur), collapse = "\n")
  }, character(1), USE.NAMES = FALSE)
}

## Save one ggplot per requested format as "{out_base}.{fmt}".
## The basename is sanitized: gene-set names may contain "/" (e.g. Reactome
## "Interferon alpha/beta signaling"), which would split the output path.
save_ggsave_formats <- function(plot, out_base, formats, width, height,
                                dpi = 300, ...) {
  validate_formats(formats)
  out_base <- file.path(
    dirname(out_base),
    gsub("[/\\\\:*?\"<>|]", "_", basename(out_base)))
  for (fmt in formats) {
    out <- sprintf("%s.%s", out_base, fmt)
    ggsave(out, plot = plot, width = width, height = height, dpi = dpi, ...)
  }
  invisible(out_base)
}

## =========================
## Utility: adaptive plot height
## =========================
calc_plot_height <- function(n,
                             base = 4,
                             per_item = 0.18,
                             min_h = 4,
                             max_h = 20) {
  h <- base + n * per_item
  h <- max(min_h, min(h, max_h))
  return(h)
}

## =========================
## Prepare ranked list
## =========================
prepare_ranked_list <- function(ranked_df) {

  if (!all(c("gene_name", "log2FoldChange") %in% colnames(ranked_df))) {
    log_msg("ERROR",
            "ranked_df must contain gene_name and log2FoldChange",
            quit = TRUE)
  }

  if (any(duplicated(ranked_df$gene_name))) {
    log_msg("WARN",
            "Duplicated gene_name detected, averaging log2FoldChange")
    ranked_df <- ranked_df %>%
      group_by(gene_name) %>%
      summarise(log2FoldChange = mean(log2FoldChange, na.rm = TRUE),
                .groups = "drop")
  }

  ranked_df <- ranked_df %>%
    filter(!is.na(log2FoldChange)) %>%
    arrange(desc(log2FoldChange))

  set.seed(123)
  ranked_df$log2FoldChange <- ranked_df$log2FoldChange +
    runif(nrow(ranked_df), -1e-5, 1e-5)

  tibble::deframe(ranked_df)
}

## =========================
## GSEA prepare
## =========================
GSEA_prepare <- function(res,
                         mode = "Gene",
                         AnnotationFile = "",
                         outfile = "") {

  log_msg("INFO", "Preparing ranked list, mode =", mode)

  if (mode == "Gene") {

    if (AnnotationFile == "") {
      log_msg("ERROR",
              "AnnotationFile is required for Gene mode",
              quit = TRUE)
    }

    anno <- fread(AnnotationFile)
    required_cols <- c("gene_id", "gene_type", "gene_name")
    if (!all(required_cols %in% colnames(anno))) {
      log_msg("ERROR",
              "Annotation file must contain:",
              paste(required_cols, collapse = ", "),
              quit = TRUE)
    }

    res <- res %>%
      rownames_to_column("gene_id") %>%
      left_join(anno, by = "gene_id") %>%
      filter(gene_type == "protein_coding")

    ranked_df <- res %>%
      select(gene_name, log2FoldChange)

  } else if (mode == "TE") {

    res <- res %>%
      rownames_to_column("index") %>%
      mutate(gene_name = word(index, 1, sep = ":"))

    ranked_df <- res %>%
      select(gene_name, log2FoldChange)

  } else {
    log_msg("ERROR", "Invalid mode:", mode, quit = TRUE)
  }

  ranked_vec <- prepare_ranked_list(ranked_df)

  if (outfile != "") {
    fwrite(
      data.table(
        gene = names(ranked_vec),
        score = ranked_vec
      ),
      file = outfile,
      sep = "\t"
    )
    log_msg("INFO", "Ranked list written to", outfile)
  }

  ranked_vec
}

gradient_bar_panel <- function(n) {

  df_grad <- data.frame(
    x = seq_len(n),
    y = 1,
    value = seq(1, -1, length.out = n)
  )

  ggplot(df_grad, aes(x, y, fill = value)) +
    geom_raster() +
    scale_fill_gradient2(
      low = "#4575B4",   # Negative
      mid = "white",
      high = "#D73027", # Positive
      midpoint = 0,
      guide = "none"
    ) +
    theme_void() +
    theme(
      plot.margin = margin(t = 0, r = 5, b = 0, l = 5)
    )
}

## =========================
## plot enrichment in gseapy style
## =========================
plot_enrichment_gseapy_style <- function(pathway,
                                         geneset,
                                         ranked_list,
                                         fgsea_row,
                                         out_base,
                                         formats = "jpeg",
                                         width = 7,
                                         height = 5,
                                         dpi = 300) {

  library(ggplot2)
  library(patchwork)

  pathway_genes <- geneset[[pathway]]
  if (is.null(pathway_genes)) {
    log_msg("WARN", "Pathway not found:", pathway)
    return(invisible(NULL))
  }

  genes <- names(ranked_list)

  hit <- genes %in% pathway_genes
  hit_idx <- which(hit)

  if (sum(hit) < 2) {
    log_msg("WARN", "Too few overlapping genes for:", pathway)
    return(invisible(NULL))
  }

  stats <- ranked_list
  Nh <- sum(hit)
  Nm <- length(stats) - Nh

  Phit  <- sum(abs(stats[hit]))
  Pmiss <- Nm

  running_es <- cumsum(
    ifelse(
      hit,
      abs(stats) / Phit,
      -1 / Pmiss
    )
  )

  df_es <- data.frame(
    position = seq_along(running_es),
    ES = running_es
  )

  peak_pos <- which.max(abs(running_es))
  peak_es  <- running_es[peak_pos]

  df_hits <- data.frame(
    position = hit_idx,
    y = 1
  )

  df_rank <- data.frame(
    position = seq_along(stats),
    score = stats
  )

  nes  <- round(fgsea_row$NES, 3)
  padj <- signif(fgsea_row$padj, 3)

  p1 <- ggplot(df_es, aes(position, ES)) +
    geom_line(color = "#D62728", linewidth = 1) +
    geom_hline(yintercept = 0,
               linetype = "dashed",
               linewidth = 0.4,
               color = "grey40") +
    geom_vline(xintercept = peak_pos,
               linetype = "dotted",
               linewidth = 0.4,
               color = "grey50") +
    labs(
      title = pathway,
      subtitle = paste0("NES = ", nes, ", adj.P = ", padj),
      y = "Enrichment score",
      x = NULL
    ) +
    theme_classic(base_size = 10) +
    theme(
      plot.title = element_text(face = "bold", size = 11,hjust = 0.5),
      plot.subtitle = element_text(size = 9,hjust = 0),
      axis.text.x = element_blank(),
      axis.ticks.x = element_blank()
    )

  p2 <- ggplot(df_hits, aes(position, y)) +
    geom_linerange(aes(ymin = 0, ymax = 1),
                   linewidth = 0.4,
                   color = "black") +
    scale_y_continuous(expand = c(0, 0)) +
    theme_void()

  p_grad <- gradient_bar_panel(length(ranked_list))
  p3 <- ggplot(df_rank, aes(position, score, fill = score)) +
    geom_area() +
    scale_fill_gradient2(
      low = "#4575B4",   # Negative（右侧）
      mid = "grey85",
      high = "#D73027", # Positive（左侧）
      midpoint = 0,
      guide = "none"
    ) +
    geom_hline(yintercept = 0,
              linewidth = 0.3,
              color = "grey40") +
    labs(
      y = "Rank metric",
      x = "Rank in ordered dataset"
    ) +
    theme_classic(base_size = 10) +
    theme(
      axis.text.x  = element_blank(),
      axis.ticks.x = element_blank()
    ) +
    annotate(
      "text",
      x = 1,
      y = max(df_rank$score),
      label = "Positive",
      hjust = 0,
      vjust = 0.5,
      size = 3,
      color = "red"
    ) +
    annotate(
      "text",
      x = nrow(df_rank),
      y = min(df_rank$score),
      label = "Negative",
      hjust = 1,
      vjust = 0.2,
      size = 3,
      color = "blue"
    )

  p <- p1 / p2 / p_grad / p3 +
    plot_layout(
      heights = c(2.2, 0.4, 0.25, 1)
    )

  save_ggsave_formats(p, out_base, formats, width = width, height = height,
                      dpi = dpi)

  invisible(p)
}




## =========================
## Waterfall plot (adaptive)
## =========================
empty_fgsea <- function() {
  data.table(
    pathway = character(0), pval = numeric(0),
    padj = numeric(0), NES = numeric(0)
  )
}

## Pathway order (top-to-bottom) on the waterfall plot. "fixed" is the
## pathway-name lexical order (radix/C-locale so every contrast and machine
## yields the same order); NES orders by descending NES; padj/pval order by
## ascending value with ties broken by descending NES and then pathway name.
order_pathways <- function(df, order_by) {
  idx <- switch(
    order_by,
    fixed = order(df$pathway, method = "radix"),
    NES = order(-df$NES, df$pathway, method = "radix"),
    padj = order(df$padj, -df$NES, df$pathway, na.last = TRUE,
                 method = "radix"),
    pval = order(df$pval, -df$NES, df$pathway, na.last = TRUE,
                 method = "radix"),
    stop(sprintf("Unsupported order_by: %s", order_by))
  )
  df$pathway[idx]
}

waterfall_plot <- function(rnk,
                           geneset,
                           out_base,
                           graph_title,
                           outfile,
                           formats = "jpeg",
                           dpi = 300,
                           min_size = 15,
                           max_size = 500,
                           order_by = "fixed") {

  log_msg("INFO", "Running fgsea")

  if (!file.exists(outfile)) {

    pathways <- gmtPathways(geneset)

    # Pre-filter by overlap size so fgsea never sees an empty gene-set
    # collection (it errors instead of returning an empty table).
    sizes <- vapply(
      pathways,
      function(p) sum(p %in% names(rnk)),
      integer(1)
    )
    pathways <- pathways[sizes >= min_size & sizes <= max_size]

    fgsea_res <- tryCatch(
      fgsea(
        pathways = pathways,
        stats = rnk,
        minSize = min_size,
        maxSize = max_size,
        nPermSimple = 10000
      ),
      error = function(e) {
        log_msg("WARN", "fgsea produced no result: ", conditionMessage(e))
        empty_fgsea()
      }
    )

    fwrite(fgsea_res, outfile)

  } else {
    fgsea_res <- fread(outfile)
  }

  if (!all(c("pathway", "pval", "padj", "NES") %in% colnames(fgsea_res))) {
    fgsea_res <- empty_fgsea()
  }

  fgsea_res <- fgsea_res %>%
    filter(!is.na(pval)) %>%
    select(pathway, pval, padj, NES) %>%
    mutate(short_name = wrap_pathway(str_remove(pathway, "^HALLMARK_")))

  ## Factor levels fix the vertical order; the first level sits at the bottom
  ## after coord_flip, so levels are the reverse of the desired top-to-bottom.
  pathway_order <- order_pathways(fgsea_res, order_by)
  short_of <- setNames(fgsea_res$short_name, fgsea_res$pathway)
  fgsea_res$short_name <- factor(
    fgsea_res$short_name,
    levels = rev(unname(short_of[pathway_order]))
  )

  if (nrow(fgsea_res) == 0) {
    log_msg("WARN", "No gene set remained; writing placeholder plot")
    p <- ggplot() +
      annotate("text", x = 0, y = 0, label = "No enriched terms", size = 6) +
      labs(x = NULL, y = NULL) +
      theme_void()
    save_ggsave_formats(p, out_base, formats, width = 10, height = 4,
                        dpi = dpi, bg = "white")
    return(invisible(fgsea_res))
  }

  n_pathway <- nrow(fgsea_res)
  height <- calc_plot_height(n_pathway)

  log_msg("INFO",
          "Plotting", n_pathway, "pathways;",
          "height =", height)

  plot_df <- fgsea_res %>%
    mutate(signif = factor(ifelse(padj < 0.05, "significant", "ns"),
                           levels = c("significant", "ns")))
  missing_levels <- setdiff(levels(plot_df$signif),
                            unique(as.character(plot_df$signif)))
  if (length(missing_levels) > 0) {
    pad <- plot_df %>%
      slice(rep(1L, length(missing_levels))) %>%
      mutate(NES = 0,
             signif = factor(missing_levels, levels = levels(plot_df$signif)))
    plot_df <- bind_rows(plot_df, pad)
  }

  p <- ggplot(plot_df,
              aes(short_name, NES)) +
    geom_col(aes(fill = signif)) +
    scale_fill_manual(
      values = c("significant" = "#D73027", "ns" = "grey65"),
      labels = c("significant (padj < 0.05)", "ns (padj >= 0.05)"),
      drop = FALSE
    ) +
    coord_flip() +
    labs(
      x = "Function Pathway",
      y = "Normalized Enrichment Score",
      fill = NULL
    ) +
    theme_bw(base_size = 10) +
    theme(
      axis.text.y = element_text(size = 7),
      axis.title.x = element_text(margin = margin(t = 14)),
      legend.position = "bottom",
      legend.margin = margin(t = 8)
    )

  save_ggsave_formats(p, out_base, formats, width = 8, height = height,
                      dpi = dpi)
  top_pathways <- fgsea_res %>%
    arrange(desc(NES)) %>%
    slice_head(n = 5)

  geneset_list <- gmtPathways(geneset)

  enrich_dir <- file.path(dirname(out_base), "enrichment_plots")
  dir.create(enrich_dir, showWarnings = FALSE)

  for (i in seq_len(nrow(top_pathways))) {
    pw <- top_pathways$pathway[i]

    outp <- file.path(
      enrich_dir,
      paste0(sanitize_filename(pw), "_enrichment")
    )

    plot_enrichment_gseapy_style(
      pathway = pw,
      geneset = geneset_list,
      ranked_list = rnk,
      fgsea_row = top_pathways[i, ],
      out_base = outp,
      formats = formats,
      dpi = dpi
    )
  }
  invisible(fgsea_res)
}

## =========================
## plotEnrichment wrapper
## =========================
plot_enrichment <- function(geneset,
                            pathway,
                            ranked_list,
                            outdir,
                            formats = "jpeg",
                            dpi = 300) {

  p <- plotEnrichment(geneset[[pathway]], ranked_list) +
    labs(title = pathway) +
    theme_classic() +
    theme(
      axis.line = element_blank(),
      panel.border = element_rect(
        colour = "black",
        fill = NA,
        linewidth = 0.2
      )
    )

  out_base <- file.path(outdir, sanitize_filename(pathway))

  save_ggsave_formats(p, out_base, formats, width = 8, height = 4,
                      dpi = dpi)
}

## =========================
## ORA annotation join
## =========================
## Join ORA statistics of the go-kegg.r tables onto the fgsea table by term
## ID (GMT description column): gsea.csv then answers "is the ORA
## significant term also GSEA significant" directly.  fgsea's padj spans the
## whole GO+KEGG universe the GMT carries; ora_* columns are the
## hypergeometric side (k / K / padj per direction).
read_ora_side <- function(files, prefix) {
  rows <- list()
  for (f in files) {
    if (!file.exists(f)) {
      log_msg("WARN", "ORA table not found:", f)
      next
    }
    d <- fread(f, data.table = FALSE)
    need <- c("ID", "p.adjust", "Count", "BgRatio")
    if (nrow(d) == 0 || !all(need %in% colnames(d))) next
    one <- data.frame(
      id = as.character(d$ID),
      padj = as.numeric(d$p.adjust),
      k = as.numeric(d$Count),
      K = as.numeric(sub("/.*", "", as.character(d$BgRatio))),
      stringsAsFactors = FALSE)
    colnames(one)[-1] <- paste0(prefix, colnames(one)[-1])
    rows[[length(rows) + 1]] <- one
  }
  if (length(rows) == 0) return(NULL)
  out <- do.call(rbind, rows)
  out[!duplicated(out$id), , drop = FALSE]
}

annotate_ora <- function(gsea_csv, gmt_file, up_tables, down_tables) {
  if (!file.exists(gsea_csv)) return(invisible(NULL))

  name2id <- character(0)
  if (file.exists(gmt_file)) {
    ln <- readLines(gmt_file, warn = FALSE)
    ln <- ln[nzchar(ln)]
    parts <- strsplit(ln, "\t", fixed = TRUE)
    name2id <- setNames(
      vapply(parts, function(p) if (length(p) >= 2) p[2] else p[1],
             character(1)),
      vapply(parts, function(p) p[1], character(1)))
  }

  res <- fread(gsea_csv, data.table = FALSE)
  if (!"pathway" %in% colnames(res)) return(invisible(NULL))
  drop_cols <- c("id", "ora_up_padj", "ora_up_k", "ora_up_K",
                 "ora_down_padj", "ora_down_k", "ora_down_K")
  res <- res[, setdiff(colnames(res), drop_cols), drop = FALSE]

  id <- unname(name2id[as.character(res$pathway)])
  up <- read_ora_side(up_tables, "ora_up_")
  down <- read_ora_side(down_tables, "ora_down_")
  spec <- list(
    list(side = up, cols = c("ora_up_padj", "ora_up_k", "ora_up_K")),
    list(side = down, cols = c("ora_down_padj", "ora_down_k", "ora_down_K")))
  for (s in spec) {
    for (col in s$cols) {
      if (is.null(s$side)) {
        res[[col]] <- rep(NA_real_, nrow(res))
      } else {
        res[[col]] <- s$side[[col]][match(id, s$side$id)]
      }
    }
  }
  res <- cbind(res[, "pathway", drop = FALSE],
               data.frame(id = id, stringsAsFactors = FALSE),
               res[, setdiff(colnames(res), "pathway"), drop = FALSE])
  fwrite(res, gsea_csv)
  log_msg("INFO", "ORA statistics annotated onto", gsea_csv)
  invisible(res)
}

parser <- ArgumentParser(description = "GSEA analysis for TE and Gene")

parser$add_argument("-m", "--mode",default = "Gene",choices = c("Gene", "TE"),type="character", help = "GSEA mode: Gene or TE")
parser$add_argument("-g", "--gmt", required = TRUE, type="character", help = "Input GMT file for gene sets")
parser$add_argument("-i", "--matrix",required = TRUE,type="character", help = "Input matrix file (DESeq2 result)")
parser$add_argument("-o", "--outdir",required = TRUE,type="character", help = "Output directory")
parser$add_argument("-a", "--annotation", required = FALSE, default = "", type="character",
                    help = "Gene annotation file for Gene mode  (including gene_id, gene_type, gene_name columns); not needed when --gene-col is set")
parser$add_argument("-t", "--graphTitle",type = "character", default = "", help = "Title for the GSEA graph")
parser$add_argument("-r", "--rewrite",action = "store_true", default = FALSE, help = "Whether to rewrite existing files")
parser$add_argument("--gene-col", type = "character", default = "",
                    help = "Column of --matrix holding gene symbols; when set, ranking is built directly from --value-col and --annotation is ignored")
parser$add_argument("--value-col", type = "character", default = "log2FoldChange",
                    help = "Column of --matrix used as ranking value (default: log2FoldChange)")
parser$add_argument("--prefix", type = "character", default = "TEcount_Gene_GSEA",
                    help = "Output filename prefix (default: TEcount_Gene_GSEA)")
parser$add_argument("--min-size", type = "integer", default = 15,
                    help = "Min gene-set overlap size kept for fgsea (default: 15)")
parser$add_argument("--max-size", type = "integer", default = 500,
                    help = "Max gene-set overlap size kept for fgsea (default: 500)")
parser$add_argument("--format", action = "append", dest = "formats", type = "character",
                    metavar = "FMT",
                    help = "Output image format (png/pdf/svg/ps/eps/tif/tiff/jpg/jpeg; repeatable). Default: jpeg")
parser$add_argument("--dpi", type = "integer", default = 300,
                    help = "Output resolution for raster formats (default: 300)")
parser$add_argument("-s", "--order-by", dest = "order_by", type = "character",
                    default = "fixed",
                    choices = c("fixed", "NES", "padj", "pval"),
                    help = paste0("Pathway order on the waterfall plot: fixed ",
                                  "(pathway-name lexical order, default), ",
                                  "NES (descending), padj (ascending) or ",
                                  "pval (ascending)"))
parser$add_argument("--ora-up", action = "append", dest = "ora_up",
                    type = "character", metavar = "TSV",
                    help = "go-kegg.r up-side ORA table (go_up.csv / kegg_up.csv / gset_up.csv); repeatable. Annotates gsea.csv with ora_up_* columns")
parser$add_argument("--ora-down", action = "append", dest = "ora_down",
                    type = "character", metavar = "TSV",
                    help = "go-kegg.r down-side ORA table (go_down.csv / kegg_down.csv / gset_down.csv); repeatable. Annotates gsea.csv with ora_down_* columns")
args <- parser$parse_args()

formats <- if (is.null(args$formats)) "jpeg" else unlist(args$formats)
validate_formats(formats)

log_msg("INFO", "Mode:", args$mode)
log_msg("INFO", "GMT:", args$gmt)
log_msg("INFO", "Matrix:", args$matrix)
log_msg("INFO", "Outdir:", args$outdir)

gsea_dir <- file.path(args$outdir, "GSEA")
dir.create(gsea_dir, recursive = TRUE, showWarnings = FALSE)

out_rnk <- file.path(gsea_dir, paste0(args$prefix, ".rnk"))
out_fgsea <- file.path(gsea_dir, paste0(args$prefix, ".csv"))
out_base <- file.path(gsea_dir, args$prefix)

if (args$mode == "Gene") {

  df <- fread(args$matrix, data.table = FALSE)

  if (args$gene_col != "") {
    # Direct ranking from symbol/value columns (pseudobulk DEG contract).
    if (!all(c(args$gene_col, args$value_col) %in% colnames(df))) {
      log_msg("ERROR",
              "Input must contain columns:", args$gene_col, "and", args$value_col,
              quit = TRUE)
    }
    if (!file.exists(out_rnk) || args$rewrite) {
      ranked_df <- df %>%
        select(gene_name = all_of(args$gene_col),
               log2FoldChange = all_of(args$value_col))
      rnk <- prepare_ranked_list(ranked_df)
      fwrite(
        data.table(
          gene = names(rnk),
          score = rnk
        ),
        file = out_rnk,
        sep = "\t"
      )
      log_msg("INFO", "Ranked list written to", out_rnk)
    } else {
      rnk_df <- fread(out_rnk)
      rnk <- setNames(rnk_df[[2]], rnk_df[[1]])
    }
  } else {
    if (args$annotation == "") {
      log_msg("ERROR",
              "--annotation is required for Gene mode without --gene-col",
              quit = TRUE)
    }
    rownames(df) <- df[[1]]
    df[[1]] <- NULL

    if (!file.exists(out_rnk) || args$rewrite) {
      rnk <- GSEA_prepare(
        df,
        mode = "Gene",
        AnnotationFile = args$annotation,
        outfile = out_rnk
      )
    } else {
      rnk_df <- fread(out_rnk)
      rnk <- setNames(rnk_df[[2]], rnk_df[[1]])
    }
  }

  waterfall_plot(
    rnk = rnk,
    geneset = args$gmt,
    out_base = out_base,
    graph_title = args$graphTitle,
    outfile = out_fgsea,
    formats = formats,
    dpi = args$dpi,
    min_size = args$min_size,
    max_size = args$max_size,
    order_by = args$order_by
  )

  annotate_ora(out_fgsea, args$gmt,
               if (is.null(args$ora_up)) character(0) else unlist(args$ora_up),
               if (is.null(args$ora_down)) character(0) else unlist(args$ora_down))

} else {
  log_msg("ERROR",
          "TE mode not implemented yet",
          quit = TRUE)
}
