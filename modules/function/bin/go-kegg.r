#!/usr/bin/env Rscript

## =========================
## GO and KEGG enrichment analysis
## Accepts DESeq2 result TSV with a gene_name column.
## =========================

suppressPackageStartupMessages({
  library(clusterProfiler)
  library(org.Hs.eg.db)
  library(org.Mm.eg.db)
  library(org.Mmu.eg.db)
  library(enrichplot)
  library(ggplot2)
  library(dplyr)
  library(argparse)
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

## Save one ggplot per requested format as "{out_base}.{fmt}".
save_ggsave_formats <- function(plot, out_base, formats, width, height,
                                dpi = 300, ...) {
  validate_formats(formats)
  for (fmt in formats) {
    out <- sprintf("%s.%s", out_base, fmt)
    ggsave(out, plot = plot, width = width, height = height, dpi = dpi, ...)
  }
  invisible(out_base)
}

## =========================
## Define up/down regulated genes
## =========================
define_up_down_genes <- function(
  infile,
  gene_col,
  value_col,
  p_col,
  lfc_cut = 1,
  p_cut = 0.05
) {
  df <- data.table::fread(infile, header = TRUE, data.table = FALSE)

  if (!all(c(gene_col, value_col, p_col) %in% colnames(df))) {
    log_msg("ERROR",
            "Input file must contain columns:",
            paste(c(gene_col, value_col, p_col), collapse = ", "),
            quit = TRUE)
  }

  up <- df %>%
    filter(!is.na(.data[[p_col]]),
           .data[[value_col]] >= lfc_cut,
           .data[[p_col]] <= p_cut) %>%
    pull(.data[[gene_col]]) %>%
    unique()

  down <- df %>%
    filter(!is.na(.data[[p_col]]),
           .data[[value_col]] <= -lfc_cut,
           .data[[p_col]] <= p_cut) %>%
    pull(.data[[gene_col]]) %>%
    unique()

  list(up = up, down = down)
}

## =========================
## Run GO or KEGG enrichment
## =========================
run_go_kegg <- function(
  genes,
  species = c("human", "mouse", "macaque"),
  type = c("go", "kegg")
) {
  species <- match.arg(species)
  type <- match.arg(type)
  if (length(genes) == 0) return(data.frame(
    ID = character(), Description = character(), GeneRatio = character(),
    BgRatio = character(), pvalue = numeric(), p.adjust = numeric(),
    qvalue = numeric(), geneID = character(), Count = integer()))

  if (species == "human") {
    OrgDb <- org.Hs.eg.db
    kegg_org <- "hsa"
  } else if (species == "macaque") {
    OrgDb <- org.Mmu.eg.db
    kegg_org <- "mcc"
  } else {
    OrgDb <- org.Mm.eg.db
    kegg_org <- "mmu"
  }

  gene_df <- tryCatch(
    bitr(genes, fromType = "SYMBOL", toType = "ENTREZID", OrgDb = OrgDb, drop = TRUE),
    error = function(e) data.frame(SYMBOL = character(0), ENTREZID = character(0))
  )

  entrez <- unique(gene_df$ENTREZID)
  if (length(entrez) == 0) return(data.frame(
    ID = character(), Description = character(), GeneRatio = character(),
    BgRatio = character(), pvalue = numeric(), p.adjust = numeric(),
    qvalue = numeric(), geneID = character(), Count = integer()))

  if (type == "go") {
    res <- enrichGO(
      gene = entrez,
      OrgDb = OrgDb,
      ont = "BP",
      pvalueCutoff = 0.05,
      qvalueCutoff = 0.05,
      readable = TRUE
    )
  } else {
    res <- enrichKEGG(
      gene = entrez,
      organism = kegg_org,
      pvalueCutoff = 0.05,
      qvalueCutoff = 0.05
    )
  }

  if (is.null(res)) return(data.frame(
    ID = character(), Description = character(), GeneRatio = character(),
    BgRatio = character(), pvalue = numeric(), p.adjust = numeric(),
    qvalue = numeric(), geneID = character(), Count = integer()))

  as.data.frame(res@result)
}

## =========================
## Back-to-back bar plot
## =========================
clean_pathway_description <- function(description) {
  description <- as.character(description)
  description[is.na(description) | !nzchar(trimws(description))] <- "Unnamed pathway"
  sub(
    " - (Mus musculus \\(house mouse\\)|Homo sapiens \\(human\\)|Macaca mulatta \\((Rhesus macaque|rhesus monkey)\\))$",
    "",
    trimws(description),
    perl = TRUE
  )
}

wrap_plot_labels <- function(labels, width = 42) {
  newline <- intToUtf8(10)
  vapply(
    labels,
    function(label) {
      label <- gsub("\\\\n", " ", label, fixed = FALSE)
      paste(strwrap(label, width = width), collapse = newline)
    },
    character(1)
  )
}

plot_back_to_back <- function(
  up_df,
  down_df,
  top = 10,
  title = "",
  out_base,
  formats = "png",
  dpi = 300
) {
  if (nrow(up_df) == 0 && nrow(down_df) == 0) {
    p <- ggplot() +
      annotate("text", x = 0, y = 0, label = "No enriched terms", size = 6) +
      labs(title = title, x = NULL, y = NULL) +
      theme_void() +
      theme(plot.title = element_text(hjust = 0.5))
    save_ggsave_formats(p, out_base, formats, width = 10, height = 4,
                        dpi = dpi, bg = "white")
    return(invisible(NULL))
  }

  parts <- list()
  if (nrow(up_df) > 0 && "pvalue" %in% colnames(up_df)) {
    parts$up <- up_df %>%
      arrange(pvalue) %>%
      slice_head(n = top) %>%
      mutate(Group = "Up", value = -log10(pvalue))
  }
  if (nrow(down_df) > 0 && "pvalue" %in% colnames(down_df)) {
    parts$down <- down_df %>%
      arrange(pvalue) %>%
      slice_head(n = top) %>%
      mutate(Group = "Down", value = -(-log10(pvalue)))
  }

  df <- bind_rows(parts)

  if (nrow(df) == 0) {
    p <- ggplot() +
      annotate("text", x = 0, y = 0, label = "No enriched terms", size = 6) +
      labs(title = title, x = NULL, y = NULL) +
      theme_void() +
      theme(plot.title = element_text(hjust = 0.5))
    save_ggsave_formats(p, out_base, formats, width = 10, height = 4,
                        dpi = dpi, bg = "white")
    return(invisible(NULL))
  }

  df$Description <- clean_pathway_description(df$Description)
  df$plot_label <- wrap_plot_labels(df$Description)
  n_labels <- length(unique(df$plot_label))
  plot_height <- max(6, min(18, 2.5 + 0.32 * n_labels))

  p <- ggplot(
    df,
    aes(x = reorder(plot_label, value),
        y = value,
        fill = Group)
  ) +
    geom_col(width = 0.7) +
    coord_flip() +
    scale_fill_manual(values = c(Up = "#D73027", Down = "#4575B4")) +
    labs(
      title = title,
      x = NULL,
      y = expression(-log[10](pvalue))
    ) +
    scale_y_continuous(expand = expansion(mult = c(0.02, 0.08))) +
    theme_minimal(base_size = 12) +
    theme(
      panel.grid = element_blank(),
      axis.line.x = element_line(color = "black"),
      axis.text.y = element_text(size = 10, lineheight = 0.9),
      plot.title = element_text(hjust = 0.5),
      plot.margin = margin(10, 24, 10, 10)
    )

  save_ggsave_formats(p, out_base, formats, width = 12, height = plot_height,
                      dpi = dpi, bg = "white")
}

## =========================
## GO/KEGG set membership GMT
## =========================
## Full annotation membership of every term the four ORA tables tested
## (the GO+KEGG background universe), as a GMT: set name = cleaned term
## description, description column = term ID, members = annotated genes.
## GSEA consumes this per unit so preranked enrichment tests the same terms
## the ORA reports and fgsea's BH correction spans the whole universe.
export_go_kegg_sets <- function(go_up, go_down, kegg_up, kegg_down,
                               species = "human", outfile = "") {
  if (species == "human") {
    OrgDb <- org.Hs.eg.db
    kegg_org <- "hsa"
  } else if (species == "macaque") {
    OrgDb <- org.Mmu.eg.db
    kegg_org <- "mcc"
  } else {
    OrgDb <- org.Mm.eg.db
    kegg_org <- "mmu"
  }

  tabs <- list(go_up, go_down, kegg_up, kegg_down)
  tabs <- tabs[vapply(tabs, nrow, integer(1)) > 0]
  if (length(tabs) == 0) {
    writeLines(character(0), outfile)
    log_msg("INFO", "No ORA terms; empty set GMT written to", outfile)
    return(invisible(NULL))
  }

  ids <- unique(unlist(lapply(tabs, function(d) as.character(d$ID))))
  desc_of <- character(0)
  for (d in tabs) {
    desc_of <- c(desc_of,
                 setNames(as.character(d$Description), as.character(d$ID)))
  }
  desc_of <- desc_of[!duplicated(names(desc_of))]

  go_ids <- grep("^GO:", ids, value = TRUE)
  kegg_ids <- setdiff(ids, go_ids)

  members <- list()

  if (length(go_ids) > 0) {
    # GOALL (propagated closure) matches clusterProfiler's ORA/GSEA
    # semantics; plain "GO" keeps direct annotations only and truncates
    # membership (e.g. GO:0098655: 2 direct vs 247 closed-over genes).
    go_map <- tryCatch(
      suppressMessages(AnnotationDbi::select(
        OrgDb, keys = go_ids, keytype = "GOALL", columns = "SYMBOL")),
      error = function(e) {
        log_msg("WARN", "GO membership lookup failed: ", conditionMessage(e))
        NULL
      })
    if (!is.null(go_map)) {
      for (id in go_ids) {
        members[[id]] <- unique(na.omit(go_map$SYMBOL[go_map$GOALL == id]))
      }
    }
  }

  if (length(kegg_ids) > 0 || TRUE) {
    kegg_dl <- NULL
    for (attempt in 1:3) {
      kegg_dl <- tryCatch(clusterProfiler::download_KEGG(kegg_org),
                          error = function(e) {
        log_msg("WARN", "KEGG membership download failed (attempt ",
                attempt, "/3): ", conditionMessage(e))
        NULL
      })
      if (!is.null(kegg_dl)) break
      if (attempt < 3) Sys.sleep(10)
    }
    if (!is.null(kegg_dl)) {
      p2e <- kegg_dl$KEGGPATHID2EXTID
      # clusterProfiler names these columns from/to; older versions use
      # PathID/ExtID.  Path side carries the prefixed pathway id (mcc01200).
      path_col <- if ("from" %in% colnames(p2e)) "from" else "PathID"
      ext_col <- if ("to" %in% colnames(p2e)) "to" else "ExtID"
      strip_prefix <- function(x) sub("^[a-z]{3}", "", as.character(x))
      path_ids <- as.character(p2e[[path_col]])
      ext_ids <- as.character(p2e[[ext_col]])
      keep <- strip_prefix(path_ids) %in% strip_prefix(kegg_ids)
      if (sum(keep) > 0) {
        sym <- tryCatch(
          suppressMessages(bitr(unique(ext_ids[keep]),
                                fromType = "ENTREZID", toType = "SYMBOL",
                                OrgDb = OrgDb, drop = TRUE)),
          error = function(e) NULL)
        if (!is.null(sym)) {
          ext2sym <- setNames(as.character(sym$SYMBOL),
                              as.character(sym$ENTREZID))
          for (id in kegg_ids) {
            ext <- ext_ids[keep][strip_prefix(path_ids[keep]) == strip_prefix(id)]
            members[[id]] <- unique(na.omit(unname(ext2sym[ext])))
          }
        }
      }
    }
  }

  # Deterministic cross-unit naming: append " (ID)" exactly when the cleaned
  # description is shared by more than one term ID in the full GO+KEGG
  # annotation (not just this unit's tables), so every unit names a term the
  # same way and set tokens are stable across the tree.
  go_desc <- tryCatch({
    suppressMessages({
      goterms <- AnnotationDbi::Ontology(GO.db::GOTERM)
      names_ <- vapply(GO.db::GOTERM, function(g) g@Term, character(1))
    })
    vapply(names_, clean_pathway_description, character(1), USE.NAMES = FALSE)
  }, error = function(e) character(0))
  kegg_desc <- character(0)
  if (exists("kegg_dl") && !is.null(kegg_dl$KEGGPATHID2NAME)) {
    kegg_desc <- vapply(as.character(kegg_dl$KEGGPATHID2NAME[, 2]),
                        clean_pathway_description, character(1),
                        USE.NAMES = FALSE)
  }
  census <- c(go_desc, kegg_desc)
  dup_desc <- names(which(table(census) > 1))
  set_names <- vapply(ids, function(id) {
    nm <- clean_pathway_description(desc_of[[id]])
    if (!nzchar(nm)) nm <- id
    if (nm %in% dup_desc) paste0(nm, " (", id, ")") else nm
  }, character(1), USE.NAMES = FALSE)

  lines <- character(0)
  for (i in seq_along(ids)) {
    genes <- members[[ids[i]]]
    if (is.null(genes) || length(genes) == 0) {
      log_msg("WARN", "No membership mapped for term ", ids[i],
              "; skipped in GMT")
      next
    }
    lines <- c(lines, paste(c(set_names[i], ids[i], genes), collapse = "\t"))
  }
  writeLines(lines, outfile)
  log_msg("INFO", "GO/KEGG set GMT with", length(lines),
          "sets written to", outfile)
  invisible(outfile)
}

## =========================
## Pipeline
## =========================
run_pipeline <- function(
  infile,
  outdir,
  species = "human",
  gene_col = "gene_name",
  value_col = "log2FoldChange",
  p_col = "padj",
  lfc_cut = 1,
  p_cut = 0.05,
  top = 10,
  formats = "png",
  dpi = 300
) {
  dir.create(outdir, recursive = TRUE, showWarnings = FALSE)
  validate_formats(formats)

  log_msg("INFO", "Defining Up / Down genes ...")
  genes <- define_up_down_genes(
    infile,
    gene_col,
    value_col,
    p_col,
    lfc_cut,
    p_cut
  )

  log_msg("INFO", "Up genes:", length(genes$up),
          "  Down genes:", length(genes$down))

  if (length(genes$up) == 0 && length(genes$down) == 0) {
    log_msg("WARN", "No significant genes; emitting empty GO/KEGG outputs.")
  }

  writeLines(genes$up, file.path(outdir, "up_genes.txt"))
  writeLines(genes$down, file.path(outdir, "down_genes.txt"))

  ora_res <- list()
  for (type in c("go", "kegg")) {
    message("Running ", toupper(type), " enrichment ...")

    up_res <- run_go_kegg(genes$up, species, type)
    down_res <- run_go_kegg(genes$down, species, type)

    write.csv(up_res, file.path(outdir, paste0(type, "_up.csv")), row.names = FALSE)
    write.csv(down_res, file.path(outdir, paste0(type, "_down.csv")), row.names = FALSE)

    plot_back_to_back(
      up_res,
      down_res,
      top = top,
      title = paste(toupper(type), "enrichment"),
      out_base = file.path(outdir, paste0(type, "_back_to_back")),
      formats = formats,
      dpi = dpi
    )
    ora_res[[type]] <- list(up = up_res, down = down_res)
  }
  export_go_kegg_sets(
    ora_res[["go"]][["up"]], ora_res[["go"]][["down"]],
    ora_res[["kegg"]][["up"]], ora_res[["kegg"]][["down"]],
    species = species,
    outfile = file.path(outdir, "go_kegg_sets.gmt")
  )
}

parser <- ArgumentParser(description = "GO and KEGG enrichment analysis for DESeq2 results")

parser$add_argument("-i", "--input", required = TRUE, type = "character",
                    help = "Input DESeq2 result TSV with gene_name column")
parser$add_argument("-o", "--outdir", required = TRUE, type = "character",
                    help = "Output directory")
parser$add_argument("-s", "--species", default = "mouse",
                    choices = c("human", "mouse", "macaque"), type = "character",
                    help = "Species: human, mouse or macaque (default: mouse)")
parser$add_argument("--gene-col", default = "gene_name", type = "character",
                    help = "Column name for gene names (default: gene_name)")
parser$add_argument("--value-col", default = "log2FoldChange", type = "character",
                    help = "Column name for log2 fold change (default: log2FoldChange)")
parser$add_argument("--p-col", default = "padj", type = "character",
                    help = "Column name for adjusted p-value (default: padj)")
parser$add_argument("--lfc-cut", type = "double", default = 1,
                    help = "Absolute log2 fold change cutoff (default: 1)")
parser$add_argument("--p-cut", type = "double", default = 0.05,
                    help = "Adjusted p-value cutoff (default: 0.05)")
parser$add_argument("--top", type = "integer", default = 10,
                    help = "Top N pathways to plot (default: 10)")
parser$add_argument("--format", action = "append", dest = "formats", type = "character",
                    metavar = "FMT",
                    help = "Output image format (png/pdf/svg/ps/eps/tif/tiff/jpg/jpeg; repeatable). Default: png")
parser$add_argument("--dpi", type = "integer", default = 300,
                    help = "Output resolution for raster formats (default: 300)")
args <- parser$parse_args()

formats <- if (is.null(args$formats)) "png" else unlist(args$formats)
validate_formats(formats)

log_msg("INFO", "Input:", args$input)
log_msg("INFO", "Outdir:", args$outdir)
log_msg("INFO", "Species:", args$species)

run_pipeline(
  infile = args$input,
  outdir = args$outdir,
  species = args$species,
  gene_col = args$gene_col,
  value_col = args$value_col,
  p_col = args$p_col,
  lfc_cut = args$lfc_cut,
  p_cut = args$p_cut,
  top = args$top,
  formats = formats,
  dpi = args$dpi
)

log_msg("INFO", "GO/KEGG analysis completed.")
