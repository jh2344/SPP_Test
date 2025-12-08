#!/usr/bin/env Rscript

# Usage (examples):
# Rscript spp_analysis.R \
#   protein_file=path/to/report.pr_matrix.tsv \
#   fasta_file=path/to/harpagifer_proteome_PD.fasta \
#   output_dir=analysis_outputs
#
# Optional: add peptide_file=path/to/diann_precursors.tsv to enable seqLogo exports.

# Lightweight installer so the script is self-contained when run on a clean R setup.
required_cran <- c("tidyverse", "janitor", "VennDiagram")
required_bioc <- c("Biostrings", "cleaver")

install_if_missing <- function(pkgs, repos = getOption("repos")) {
  to_install <- pkgs[!vapply(pkgs, requireNamespace, logical(1), quietly = TRUE)]
  if (length(to_install)) {
    install.packages(to_install, repos = repos)
  }
}

install_if_missing(required_cran)

if (!requireNamespace("BiocManager", quietly = TRUE)) {
  install.packages("BiocManager")
}
BiocManager::install(required_bioc, update = FALSE, ask = FALSE)

suppressPackageStartupMessages({
  library(tidyverse)
  library(janitor)
  library(Biostrings)
  library(cleaver)
  library(VennDiagram)
})

#--------------------------------------
# Helper functions
#--------------------------------------
parse_args <- function() {
  args <- commandArgs(trailingOnly = TRUE)
  defaults <- list(
    protein_file = "report.pr_matrix.tsv",           # example DIA-NN protein table
    peptide_file = NULL,
    fasta_file = "harpagifer_proteome_PD.fasta",     # example FASTA
    known_sg_file = "data/stress_granule_rbp_reference.csv",
    known_rbp_file = NULL,
    output_dir = "SPP_output",
    fc_cut = 2,
    abund_cut = 6,
    min_len = 6,
    max_len = 30,
    plus_pattern = "SPP_plus\\.raw$",
    minus_pattern = "SPP_minus\\.raw$"
  )

  if (length(args) == 0) return(defaults)

  for (arg in args) {
    if (!grepl("=", arg)) next
    kv <- strsplit(arg, "=", fixed = TRUE)[[1]]
    key <- kv[1]
    val <- kv[2]
    if (key %in% names(defaults)) {
      defaults[[key]] <- val
    }
  }

  numeric_fields <- c("fc_cut", "abund_cut", "min_len", "max_len")
  for (f in numeric_fields) {
    defaults[[f]] <- as.numeric(defaults[[f]])
  }
  defaults
}

get_tryptic_peptide_count <- function(seq, min_len = 6, max_len = 30) {
  pep <- cleaver::cleave(seq, enzym = "trypsin")[[1]]
  sum(nchar(pep) >= min_len & nchar(pep) <= max_len)
}

get_gene_symbol <- function(x) {
  x1 <- strsplit(ifelse(is.na(x), "", x), ";")[[1]][1]
  parts <- strsplit(x1, "_")[[1]]
  if (length(parts) >= 3) {
    return(parts[3])
  } else {
    return(x1)
  }
}

annotate_known <- function(df, known_sg_genes, known_rbp_genes) {
  df %>% mutate(
    in_known_sg = gene_symbol %in% known_sg_genes,
    in_known_rbp = gene_symbol %in% known_rbp_genes,
    known_status = case_when(
      in_known_sg & in_known_rbp ~ "Known SG & RBP",
      in_known_sg ~ "Known SG",
      in_known_rbp ~ "Known RBP",
      TRUE ~ "Novel_candidate"
    )
  )
}

write_if_any <- function(df, path) {
  if (!is.null(df) && nrow(df) > 0) {
    readr::write_tsv(df, path)
  } else {
    readr::write_tsv(tibble(), path)
  }
}

#--------------------------------------
# Main workflow
#--------------------------------------
main <- function() {
  args <- parse_args()

  if (is.null(args$protein_file) || is.null(args$fasta_file)) {
    stop("Provide at least protein_file= and fasta_file= arguments.")
  }

  if (!file.exists(args$protein_file)) {
    stop("protein_file not found: ", args$protein_file,
         "\nPass protein_file=... or place report.pr_matrix.tsv beside the script.")
  }
  if (!file.exists(args$fasta_file)) {
    stop("fasta_file not found: ", args$fasta_file,
         "\nPass fasta_file=... (e.g., path/to/harpagifer_proteome_PD.fasta).")
  }

  dir.create(args$output_dir, showWarnings = FALSE, recursive = TRUE)

  # 1) Load protein-level DIA-NN output
  prot_raw <- readr::read_tsv(args$protein_file, show_col_types = FALSE) %>%
    janitor::clean_names()

  find_intensity_column <- function(pattern, cols) {
    direct <- grep(pattern, cols, value = TRUE)
    if (length(direct) == 1) return(direct)
    # Fallback: try matching on basenames in case DIA-NN stored full paths
    base_hits <- cols[grepl(pattern, basename(cols))]
    if (length(base_hits) == 1) return(base_hits)
    stop(
      "Could not uniquely identify columns with pattern '", pattern, "'.\n",
      "Matched columns: ", paste(c(direct, base_hits), collapse = ", "), "\n",
      "Supply plus_pattern=/minus_pattern that match your column names (see header)."
    )
  }

  minus_col <- find_intensity_column(args$minus_pattern, colnames(prot_raw))
  plus_col  <- find_intensity_column(args$plus_pattern,  colnames(prot_raw))

  # 2) Compute theoretical peptides for iBAQ
  aa <- Biostrings::readAAStringSet(args$fasta_file)
  fasta_tbl <- tibble(
    fasta_id = sub(" .*", "", names(aa)),
    seq = as.character(aa)
  )

  message("Digesting proteome to estimate observable peptides for iBAQ...")
  digest_df <- fasta_tbl %>%
    mutate(n_tryptic_peptides = purrr::map_int(seq, get_tryptic_peptide_count,
                                              min_len = args$min_len,
                                              max_len = args$max_len)) %>%
    select(fasta_id, n_tryptic_peptides)

  prot_groups_ibaq <- prot_raw %>%
    select(protein_group, n_proteotypic_sequences, everything()) %>%
    mutate(group_member = strsplit(protein_group, ";")) %>%
    tidyr::unnest(group_member) %>%
    left_join(digest_df, by = c("group_member" = "fasta_id")) %>%
    group_by(protein_group) %>%
    summarise(
      n_tryptic_group = sum(n_tryptic_peptides, na.rm = TRUE),
      n_prot_seq = dplyr::first(n_proteotypic_sequences),
      .groups = "drop"
    ) %>%
    mutate(n_peptides_ibaq = case_when(
      n_tryptic_group > 0 ~ n_tryptic_group,
      !is.na(n_prot_seq) & n_prot_seq > 0 ~ n_prot_seq,
      TRUE ~ NA_real_
    ))

  prot_ibaq <- prot_raw %>%
    left_join(prot_groups_ibaq, by = c("protein_group" = "protein_group")) %>%
    mutate(
      intensity_minus = .data[[minus_col]],
      intensity_plus = .data[[plus_col]],
      ibaq_minus = intensity_minus / n_peptides_ibaq,
      ibaq_plus = intensity_plus / n_peptides_ibaq
    ) %>%
    rowwise() %>%
    mutate(gene_symbol = get_gene_symbol(genes)) %>%
    ungroup()

  # 3) Presence/absence and venn
  prot_presence <- prot_ibaq %>%
    mutate(
      present_minus = !is.na(ibaq_minus) & ibaq_minus > 0,
      present_plus = !is.na(ibaq_plus) & ibaq_plus > 0,
      category_presence = case_when(
        present_plus & !present_minus ~ "plus_only",
        present_minus & !present_plus ~ "minus_only",
        present_plus & present_minus ~ "shared",
        TRUE ~ "none"
      )
    )

  genes_minus <- prot_presence %>% filter(present_minus) %>% pull(gene_symbol) %>% unique()
  genes_plus  <- prot_presence %>% filter(present_plus) %>% pull(gene_symbol) %>% unique()

  venn_plot <- VennDiagram::venn.diagram(
    x = list(SPP_minus = genes_minus, SPP_plus = genes_plus),
    filename = NULL,
    fill = c("#56B4E9", "#E69F00"),
    alpha = 0.5,
    cex = 1.5,
    cat.cex = 1.5,
    main = "SPP minus vs plus (iBAQ presence)"
  )
  png(file.path(args$output_dir, "SPP_venn_minus_plus.png"), width = 800, height = 800)
  grid::grid.draw(venn_plot)
  dev.off()

  # 4) Unique and enriched lists
  unique_plus <- prot_presence %>% filter(category_presence == "plus_only")
  unique_minus <- prot_presence %>% filter(category_presence == "minus_only")

  epsilon <- 1
  prot_fc <- prot_presence %>%
    mutate(
      log2_ibaq_plus = log2(ibaq_plus + epsilon),
      log2_ibaq_minus = log2(ibaq_minus + epsilon),
      log2_fc_plus_vs_minus = log2_ibaq_plus - log2_ibaq_minus,
      mean_log10_ibaq = log10((ibaq_plus + ibaq_minus) / 2 + epsilon)
    ) %>%
    mutate(high_enriched_plus = log2_fc_plus_vs_minus >= args$fc_cut &
             mean_log10_ibaq >= args$abund_cut)

  high_plus <- prot_fc %>% filter(high_enriched_plus)

  # 5) Known SG/RBP annotation
  known_sg_genes <- known_rbp_genes <- character()
  if (!is.null(args$known_sg_file) && file.exists(args$known_sg_file)) {
    known_sg_genes <- readr::read_tsv(args$known_sg_file, show_col_types = FALSE)[[1]] %>% unique()
  }
  if (!is.null(args$known_rbp_file) && file.exists(args$known_rbp_file)) {
    known_rbp_genes <- readr::read_tsv(args$known_rbp_file, show_col_types = FALSE)[[1]] %>% unique()
  }

  unique_plus_annot <- annotate_known(unique_plus, known_sg_genes, known_rbp_genes)
  high_plus_annot <- annotate_known(high_plus, known_sg_genes, known_rbp_genes)

  novel_unique_plus <- unique_plus_annot %>% filter(known_status == "Novel_candidate")
  novel_high_plus <- high_plus_annot %>% filter(known_status == "Novel_candidate")

  # 6) Volcano-esque plot
  plot_df <- prot_fc %>%
    mutate(
      volcano_cat = case_when(
        category_presence == "plus_only" ~ "plus_only",
        category_presence == "minus_only" ~ "minus_only",
        high_enriched_plus ~ "high_enriched_plus",
        TRUE ~ "other"
      )
    ) %>%
    filter(
      is.finite(log2_fc_plus_vs_minus),
      is.finite(mean_log10_ibaq)
    )

  p_volcano <- ggplot(plot_df, aes(x = log2_fc_plus_vs_minus,
                                   y = mean_log10_ibaq,
                                   colour = volcano_cat)) +
    geom_hline(yintercept = args$abund_cut, linetype = "dashed") +
    geom_vline(xintercept = c(-args$fc_cut, args$fc_cut), linetype = "dashed") +
    geom_point(alpha = 0.6, size = 1.5) +
    scale_colour_manual(values = c(
      plus_only = "#D55E00",
      minus_only = "#0072B2",
      high_enriched_plus = "#E41A1C",
      other = "grey80"
    )) +
    labs(
      x = "log2 iBAQ (SPP_plus / SPP_minus)",
      y = "mean log10 iBAQ",
      colour = "Category",
      title = "SPP plus vs minus – volcano-esque plot"
    ) +
    theme_bw()

  ggsave(file.path(args$output_dir, "SPP_volcano_quadrant_plot.png"),
         p_volcano, width = 7, height = 6, dpi = 300)

  # 7) Export lists for downstream tools
  write_if_any(prot_ibaq, file.path(args$output_dir, "proteins_with_ibaq.tsv"))
  write_if_any(unique_plus, file.path(args$output_dir, "unique_SPP_plus_proteins.tsv"))
  write_if_any(unique_minus, file.path(args$output_dir, "unique_SPP_minus_proteins.tsv"))
  write_if_any(unique_plus_annot, file.path(args$output_dir, "unique_SPP_plus_annotated.tsv"))
  write_if_any(high_plus_annot, file.path(args$output_dir, "highly_enriched_SPP_plus_annotated.tsv"))
  write_if_any(novel_unique_plus, file.path(args$output_dir, "novel_SG_candidates_unique_plus.tsv"))
  write_if_any(novel_high_plus, file.path(args$output_dir, "novel_SG_candidates_high_enriched_plus.tsv"))

  write_if_any(unique_plus_annot %>% distinct(gene_symbol),
               file.path(args$output_dir, "gene_list_unique_plus_for_DAVID.tsv"))
  write_if_any(high_plus_annot %>% distinct(gene_symbol),
               file.path(args$output_dir, "gene_list_high_plus_for_DAVID.tsv"))
  write_if_any(novel_unique_plus %>% distinct(gene_symbol),
               file.path(args$output_dir, "gene_list_novel_unique_plus_for_DAVID.tsv"))
  write_if_any(novel_high_plus %>% distinct(gene_symbol),
               file.path(args$output_dir, "gene_list_novel_high_plus_for_DAVID.tsv"))

  write_if_any(novel_high_plus %>% select(gene_symbol, protein_names, protein_group),
               file.path(args$output_dir, "novel_high_plus_for_D2P2.tsv"))
  write_if_any(novel_unique_plus %>% select(gene_symbol, protein_names, protein_group),
               file.path(args$output_dir, "novel_unique_plus_for_D2P2.tsv"))

  # 8) Optional peptide-level exports for seqLogo
  if (!is.null(args$peptide_file) && file.exists(args$peptide_file)) {
    pep_raw <- readr::read_tsv(args$peptide_file, show_col_types = FALSE)
    minus_col_p <- find_intensity_column(args$minus_pattern, colnames(pep_raw))
    plus_col_p  <- find_intensity_column(args$plus_pattern,  colnames(pep_raw))

    pep <- pep_raw %>%
      mutate(
        intensity_minus = .data[[minus_col_p]],
        intensity_plus = .data[[plus_col_p]],
        log2_fc_plus_vs_minus = log2((intensity_plus + 1) / (intensity_minus + 1)),
        gene_symbol = purrr::map_chr(Genes, get_gene_symbol)
      )

    pep_annot <- pep %>%
      left_join(high_plus_annot %>% select(Protein.Group, gene_symbol, known_status,
                                           high_enriched_plus, category_presence),
                by = c("Protein.Group", "gene_symbol"))

    novel_high_plus_peptides <- pep_annot %>%
      filter(high_enriched_plus == TRUE, known_status == "Novel_candidate") %>%
      distinct(Stripped.Sequence)

    write_if_any(novel_high_plus_peptides,
                 file.path(args$output_dir, "novel_high_plus_peptides_for_seqLogo.tsv"))
  }

  message("SPP pipeline finished. Outputs written to: ", args$output_dir)
}

if (identical(environment(), globalenv())) {
  main()
}
