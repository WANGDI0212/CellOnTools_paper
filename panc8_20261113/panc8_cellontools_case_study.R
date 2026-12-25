## ============================================================================
## panc8 CellOnTools case study
##
## This script follows the six-stage pbmc3k CellOnTools case study:
##   1. load Cell Ontology and panc8; inspect QC and construct UMAPs;
##   2. map published cell-type labels to reviewed Cell Ontology terms;
##   3. inspect ontology hierarchy, common ancestors, and similarity;
##   4. roll pancreatic epithelial annotations up to broader compartments;
##   5. compare marker-gene enrichment across the published annotations;
##   6. summarize concordance and save the annotated object and provenance.
##
## Outputs:
##   tables     -> <out>/tables/*.csv
##   figures    -> <out>/figures/*.pdf
##   ontology   -> <out>/cl.obo
##   provenance -> <out>/sessionInfo.txt and <out>/tables/run_provenance.csv
##   parameters -> <out>/run_parameters.R
##   object     -> <out>/panc8_cellontools_annotated.rds
##
## Run with Rscript --vanilla panc8_cellontools_case_study.R [--review-only | --figures-only]
## --figures-only redraws all 14 PDFs from the existing local results.
## This mode does not run integration, differential expression, enrichment or mapping.
## --review-only refreshes live candidate evidence without changing the dictionary.
## The default analysis can run offline with the two archived OBO files.
## PANC8_CL_RELEASE=latest resolves the current official date for a new analysis.
## Alternate dates write to a separate directory. The manuscript date is pinned.
## panc8 contains previously processed cells from multiple technologies.
## Keep the distributed cells and published labels. Do not apply PBMC-specific
## filtering thresholds or describe every platform's RNA total as UMI counts.
## Markers are calculated from normalized RNA, not integrated expression.
## This is an annotation-concordance case study, not a blinded benchmark.
## ============================================================================

options(stringsAsFactors = FALSE)
set.seed(42)

suppressPackageStartupMessages({
  library(CellOnTools)
  library(Seurat)
  library(SeuratData)
  library(ggplot2)
})


started_utc <- format(Sys.time(), tz = "UTC", usetz = TRUE)
stopifnot(as.character(packageVersion("CellOnTools")) == "0.2.1")
review_only <- "--review-only" %in% commandArgs(trailingOnly = TRUE)
figures_only <- "--figures-only" %in% commandArgs(trailingOnly = TRUE)
if (figures_only && review_only) stop("Choose one mode at a time.")
requested <- Sys.getenv("PANC8_CL_RELEASE", "2026-11-13")
if (figures_only && requested == "latest") stop("Use the archived release date for offline plotting.")
if (requested == "latest") {
  requested <- CLversion(online = TRUE)$latest_release
  if (is.na(requested)) stop("Could not verify the latest official CL release.")
}
stopifnot(grepl("^[0-9]{4}-[0-9]{2}-[0-9]{2}$", requested))
## --- Output locations --------------------------------------------------------
script_dir <- local({
  a <- grep("^--file=", commandArgs(FALSE), value = TRUE)
  if (length(a)) {
    dirname(normalizePath(sub("^--file=", "", a[1]), winslash = "/"))
  } else if (!is.null(sys.frames()[[1]]$ofile)) {
    dirname(normalizePath(sys.frames()[[1]]$ofile, winslash = "/"))
  } else {
    getwd()
  }
})


base_dir <- file.path(script_dir, "panc8_results")
out_dir <- if (requested == "2026-11-13") base_dir else paste0(base_dir, "_", requested)
review_dir <- file.path(out_dir, "review")
compare_dir <- file.path(out_dir, "version_comparison")
if (!figures_only) {
  for (d in c(review_dir, compare_dir)) dir.create(d, recursive = TRUE, showWarnings = FALSE)
}
table_dir <- file.path(out_dir, "tables")
fig_dir   <- file.path(out_dir, "figures")
if (figures_only && !dir.exists(table_dir)) stop("Missing archived panc8 tables.")
for (d in c(table_dir, fig_dir)) dir.create(d, recursive = TRUE, showWarnings = FALSE)

save_tab <- function(x, file, row.names = FALSE) {
  utils::write.csv(x, file.path(table_dir, file), row.names = row.names, fileEncoding = "UTF-8")
}
save_fig <- function(plot, file, width = 8, height = 6, dir = fig_dir){
  ggsave(file.path(dir, file), plot, width = width, height = height,
         dpi = 300, bg = "white", device = grDevices::cairo_pdf)
}

wrap_label <- function(x, width = 24) {
  vapply(x, function(s) {
    if (is.na(s) || !nzchar(s)) return(NA_character_)
    paste(strwrap(s, width = width), collapse = "\n")
  }, character(1))
}

## Shared plotting functions for the full workflow and offline figure replay.
## All sizes are in inches. Preserve each original cell, label and embedding.
panc8_panel <- function() {
  theme_classic(base_size = 11) +
    theme(plot.title = element_text(hjust = 0.5, face = "bold"),
          axis.text = element_text(colour = "black"),
          axis.title = element_text(colour = "black"),
          axis.line = element_blank(),
          axis.ticks = element_line(colour = "black", linewidth = 0.3),
          panel.border = element_rect(colour = "black", fill = NA, linewidth = 0.3),
          panel.grid = element_blank())
}

plot_panc8_qc <- function(qc_df) {
  # Platform-specific QC remains a boxplot. PBMC filtering thresholds do not apply.
  save_fig(
    ggplot(qc_df, aes(tech, value, fill = tech)) +
      geom_boxplot(outlier.size = 0.15, linewidth = 0.3) +
      facet_wrap(~metric, scales = "free_y", ncol = 1) +
      labs(x = NULL, y = NULL, title = "panc8 QC by technology") +
      scale_y_continuous(labels = scales::label_number(big.mark = ",")) +
      panc8_panel() +
      theme(legend.position = "none",
            panel.grid.major.y = element_line(colour = "grey90", linewidth = 0.25),
            strip.background = element_rect(fill = "grey95", colour = "black", linewidth = 0.3),
            strip.text = element_text(face = "bold", colour = "black"),
            panel.spacing = grid::unit(0.7, "lines")),
    "panc8_qc_distributions.pdf", width = 6, height = 7)
}

plot_panc8_umap <- function(object, reduction, group, title, file) {
  # The panel contains 14,890 points. Preserve point density and use the PBMC square canvas.
  pre <- reduction == "umap.unintegrated"
  use_key <- pre || group == "tech"
  p <- DimPlot(object, reduction = reduction, group.by = group, label = FALSE,
               pt.size = 0.2, shuffle = TRUE, seed = 42, raster = FALSE, combine = FALSE)[[1]] +
    labs(x = "UMAP 1", y = "UMAP 2", title = title) + panc8_panel()
  if (use_key) {
    p <- p + guides(colour = guide_legend(ncol = 3, byrow = TRUE,
                                         override.aes = list(size = 2.1))) +
      theme(legend.position = "bottom", legend.title = element_blank(),
            legend.text = element_text(size = 8), legend.spacing.x = grid::unit(1.5, "mm"),
            legend.key.size = grid::unit(3.6, "mm"), legend.margin = margin(0, 0, 0, 0))
  } else {
    xy <- Embeddings(object, reduction = reduction)
    groups <- object[[]][rownames(xy), group]
    anchors <- aggregate(data.frame(x = xy[, 1], y = xy[, 2]), list(term = groups), median)
    anchors$label <- wrap_label(anchors$term, 22)
    p <- p + ggrepel::geom_text_repel(
      data = anchors, aes(x, y, label = label), inherit.aes = FALSE, seed = 42,
      size = if (group == "cellontools_rollup_label") 3.5 else 3.2,
      bg.color = "white", bg.r = 0.08, lineheight = 0.95,
      box.padding = 0.25, point.padding = 0.55, min.segment.length = 0,
      max.overlaps = Inf, segment.size = 0.25, segment.color = "grey45") +
      scale_x_continuous(expand = expansion(mult = 0.10)) +
      scale_y_continuous(expand = expansion(mult = 0.08)) +
      theme(legend.position = "none")
  }
  save_fig(p, file, width = 4, height = 4)
}

plot_panc8_full <- function(cl_ids, cl_data) {
  save_fig(
    CLhierarchyPlot(cl_ids, cl_data, include_ancestors = TRUE, max_hops = NULL,
                    show_id = TRUE, label_size = 2.5, node_size = 2,
                    query_color = "#D62728", ancestor_color = "#4C78A8"),
    "panc8_cell_ontology_hierarchy.pdf", width = 15, height = 10
  )
}

draw_panc8_hierarchy <- function(nodes, edges) {
  nodes$node_class <- factor(nodes$node_class, levels = c("Ontology ancestors", "Reviewed panc8 terms"))
  ## CLhierarchy returns child-to-parent edges; reverse only for the display.
  graph <- igraph::graph_from_data_frame(data.frame(from = edges$to, to = edges$from),
                                        vertices = nodes, directed = TRUE)
  ggraph(graph, layout = "sugiyama") +
    geom_edge_diagonal(colour = "#AEB8C2", linewidth = 0.45, alpha = 0.9,
                       arrow = grid::arrow(length = grid::unit(1.5, "mm"), type = "closed"),
                       end_cap = ggraph::circle(2, "mm")) +
    geom_node_point(aes(fill = node_class), shape = 21, size = 3, colour = "white") +
    geom_node_label(aes(label = plot_label, fill = node_class), size = 2.9,
                    label.size = 0.2, label.padding = grid::unit(0.14, "lines"),
                    lineheight = 0.95, repel = TRUE, max.overlaps = Inf, seed = 42,
                    box.padding = 0.4, point.padding = 0.24, min.segment.length = 0,
                    show.legend = FALSE) +
    scale_fill_manual(values = c("Ontology ancestors" = "#E8EEF5", "Reviewed panc8 terms" = "#E9A174")) +
    labs(fill = NULL, title = "panc8 Cell Ontology hierarchy") +
    theme_void(base_size = 11) +
    theme(legend.position = "bottom", plot.title = element_text(face = "bold", hjust = 0.5),
          plot.margin = margin(18, 24, 18, 24))
}

save_panc8_hierarchy <- function(p) {
  save_fig(p, "panc8_cell_ontology_hierarchy_pub.pdf", width = 10, height = 6.5)
}

plot_panc8_lin <- function(sim_lin) {
  p_similarity <- pheatmap::pheatmap(sim_lin, color = colorRampPalette(c("#F7FBFF", "#08306B"))(100),
                           breaks = seq(0, 1, length.out = 101), border_color = "white",
                           treeheight_row = 12, treeheight_col = 12, fontsize = 9,
                           show_colnames = FALSE, silent = TRUE)
  save_fig(p_similarity$gtable, "panc8_cl_similarity_heatmap.pdf", width = 6, height = 3.5)
}

plot_panc8_enrichment <- function(compare_res) {
  p_enrichment <- enrichplot::dotplot(compare_res, showCategory = 5, font.size = 9) +
    scale_y_discrete(labels = function(x) wrap_label(x, 50)) +
    ggtitle("CellOnTools marker enrichment across panc8 annotations") +
    theme(plot.title = element_text(hjust = 0.5), axis.text.x = element_text(angle = 40, hjust = 1))
  # Match the 10 x 15.6 in PBMC3K panel. Allow extra height for larger future sets.
  enrichment_height <- max(15.6, 3 + 0.225 * length(unique(p_enrichment$data$Description)))
  save_fig(p_enrichment, "panc8_marker_enrichment_dotplot.pdf", width = 10, height = enrichment_height)
}

plot_panc8_beta <- function(beta_enr) {
    save_fig(
      enrichplot::dotplot(beta_enr, showCategory = 15) +
        scale_x_continuous(expand = expansion(mult = 0.08)) +
        scale_y_discrete(labels = function(x) wrap_label(x, 45), expand = expansion(add = 0.8)) +
        theme_classic(base_size = 11) +
        theme(
          plot.title = element_blank(),
          axis.text = element_text(colour = "black"),
          axis.title = element_text(colour = "black"),
          axis.line = element_blank(),
          axis.ticks = element_line(colour = "black", linewidth = 0.3),
          panel.border = element_rect(colour = "black", fill = NA, linewidth = 0.3),
          panel.grid.major = element_blank(),
          panel.grid.minor = element_blank(),
          plot.margin = margin(10, 14, 10, 10)
        ),
      "panc8_beta_marker_enrichment_dotplot.pdf", width = 6.5, height = 4
    )
}

plot_panc8_concordance <- function(annotation) {
  plot_df <- annotation
  plot_df$neg_log10_padj <- -log10(pmax(plot_df$p.adjust, .Machine$double.xmin))
  ## Include the original label on x: the two stellate states share a CL identity.
  plot_df$reference_axis <- paste0(plot_df$seurat_label, "\n", plot_df$standardized_label)
  plot_df$reference_axis <- factor(plot_df$reference_axis, levels = unique(plot_df$reference_axis))
  plot_df$cl_term <- factor(plot_df$cl_term, levels = unique(plot_df$cl_term))
  save_fig(
    ggplot(plot_df, aes(x = reference_axis, y = cl_term, size = neg_log10_padj,
                        colour = lin_to_standardized, shape = relationship)) +
      geom_point() +
      scale_shape_manual(values = c(ancestor = 16, descendant = 17, exact = 15, other = 18)) +
      scale_size_continuous(range = c(2.8, 7.5)) +
      scale_color_gradient(low = "#327eba", high = "#e06663", limits = c(0, 1)) +
      scale_y_discrete(labels = function(x) wrap_label(x, 34)) +
      labs(x = "Original annotations and standardized CL terms", y = "Marker-enriched CL terms",
           size = "-log10(adj. P)", colour = "Lin similarity", shape = "CL relationship") +
      panc8_panel() +
      theme(plot.title = element_blank(),
            axis.text.x = element_text(angle = 55, hjust = 1, size = 8, lineheight = 0.92),
            panel.grid.major = element_line(colour = "grey90", linewidth = 0.25),
            plot.margin = margin(10, 14, 10, 10)),
    "panc8_marker_cl_annotation_concordance.pdf", width = 8.5, height = 6.5)
}

plot_panc8_sensitivity <- function(summary_table) {
  # Only the three backgrounds measured at all four lengths form a complete grid.
  # The separate assay-only top-25 check stays in sensitivity_summary.csv.
  visual <- subset(summary_table, background != "assay")
  denom <- unique(visual$n_groups)
  stopifnot(length(denom) == 1L, denom == 13L, nrow(visual) == 24L,
            setequal(visual$method, c("exploratory", "pure_significance")),
            setequal(visual$background, c("database", "detected", "eligible")),
            setequal(visual$top_n, c(10L, 25L, 50L, 100L)),
            all(table(visual$background, visual$top_n, visual$method) == 1L))
  visual$rule <- ifelse(visual$method == "exploratory", "Tenfold window and ancestor count", "Minimum adjusted P")
  visual$background_name <- factor(visual$background, levels = c("database", "detected", "eligible"),
                                   labels = c("Marker database", "Detected RNA genes", "Group-specific eligible genes"))
  heat <- rbind(transform(visual, measure = "Exact ID", count = exact_matches),
                transform(visual, measure = "Exact or ancestor-related", count = ancestor_descendant_comparable))
  heat$measure <- factor(heat$measure, levels = c("Exact ID", "Exact or ancestor-related"))
  save_fig(
    ggplot(heat, aes(factor(top_n, levels = c(10, 25, 50, 100)), background_name, fill = count)) +
      geom_tile(colour = "white", linewidth = 1) +
      geom_text(aes(label = paste0(count, "/", n_groups), colour = count / n_groups >= 2/3), size = 4.2) +
      scale_colour_manual(values = c("FALSE" = "#102E3F", "TRUE" = "white"), guide = "none") +
      scale_fill_gradient(low = "#F0F6F7", high = "#115778", limits = c(0, denom), guide = "none") +
      scale_y_discrete(limits = rev(levels(visual$background_name))) +
      facet_grid(measure ~ rule) +
      labs(title = "panc8 marker concordance across analysis settings",
           x = "Markers per annotation group", y = NULL) +
      theme_minimal(base_size = 11) +
      theme(panel.grid = element_blank(), strip.text = element_text(face = "bold"),
            plot.title = element_text(face = "bold"), strip.text.y = element_text(angle = 0),
            plot.margin = margin(14, 18, 14, 14)),
    "panc8_marker_sensitivity.pdf", width = 11.5, height = 5.3)
}

## Offline replay uses stored coordinates, CL IDs and statistical results.
## Reconstruct only the S4 containers needed by enrichplot. No statistical tests run here.
replot_panc8 <- function() {
  suppressPackageStartupMessages({
    library(ggraph)
    library(igraph)
  })
  loadNamespace("enrichplot")
  tab <- function(name, ...) read.csv(
    file.path(table_dir, paste0("panc8_", name, ".csv")),
    check.names = FALSE, fileEncoding = "UTF-8", ...)
  prov <- read.csv(file.path(table_dir, "run_provenance.csv"), stringsAsFactors = FALSE)
  stopifnot(prov$ontology_sha256 == cl_version$ontology_sha256,
            prov$CellOnTools_version == cl_version$package_version)
  panc_final <- readRDS(file.path(out_dir, "panc8_cellontools_annotated.rds"))
  stopifnot(identical(panc_final@misc$cellontools_case_study$provenance$script_md5, prov$script_md5))
  input <- tab("input_metadata")
  coords <- tab("umap_coordinates")
  stopifnot(identical(coords$cell, input$cell), setequal(colnames(panc_final), coords$cell))
  for (key in c("umap.unintegrated", "umap")) {
    xy <- Embeddings(panc_final, reduction = key)[coords$cell, , drop = FALSE]
    stopifnot(max(abs(xy - as.matrix(coords[, colnames(xy)]))) < 1e-9)
  }
  n_rollup_groups <- length(unique(panc_final$cellontools_rollup_label))
  qc_df <- rbind(
    data.frame(tech = panc_final$tech, metric = "Detected genes", value = panc_final$nFeature_RNA),
    data.frame(tech = panc_final$tech, metric = "RNA total (platform-dependent)", value = panc_final$nCount_RNA),
    data.frame(tech = panc_final$tech, metric = "% mitochondrial", value = panc_final$percent.mt))
  groups <- tab("reviewed_cl_dictionary")
  cl_ids <- unique(groups$cl_id)
  marker_rows <- tab("top25_seurat_markers")
  clusters <- split(marker_rows$gene, factor(marker_rows$cluster, levels = unique(marker_rows$cluster)))
  results <- tab("marker_enrichment_by_annotation")
  results$Cluster <- factor(results$Cluster, levels = names(clusters))
  stopifnot(!anyNA(results$Cluster))
  cc <- methods::new("compareClusterResult", compareClusterResult = results,
                     geneClusters = clusters, fun = "enricher", readable = FALSE)
  beta <- tab("beta_marker_enrichment")
  be <- methods::new("enrichResult", result = beta, gene = clusters[["beta"]],
                     pvalueCutoff = 0.05, qvalueCutoff = 0.2, pAdjustMethod = "BH",
                     readable = FALSE, ontology = "UNKNOWN")
  stopifnot(nrow(as.data.frame(cc)) == nrow(results), nrow(as.data.frame(be)) == nrow(beta))
  message("Drawing archived QC and both UMAPs...")
  plot_panc8_qc(qc_df)
  plot_panc8_umap(panc_final, "umap.unintegrated", "celltype", "Seurat annotations before RPCA",
                  "panc8_umap_unintegrated_annotations.pdf")
  plot_panc8_umap(panc_final, "umap.unintegrated", "tech", "panc8 (technology, before RPCA)",
                  "panc8_umap_unintegrated_technology.pdf")
  plot_panc8_umap(panc_final, "umap", "celltype", "panc8 (Seurat annotations)",
                  "panc8_umap_seurat_annotations.pdf")
  plot_panc8_umap(panc_final, "umap", "tech", "panc8 (technology, after RPCA)",
                  "panc8_umap_technology.pdf")
  plot_panc8_umap(panc_final, "umap", "cellontools_cl_label", "panc8 (Cell Ontology)",
                  "panc8_umap_cell_ontology.pdf")
  plot_panc8_umap(panc_final, "umap", "cellontools_rollup_label",
                  sprintf("CellOnTools roll-up (%d groups)", n_rollup_groups),
                  "panc8_umap_cell_ontology_rollup.pdf")
  message("Drawing ontology and similarity...")
  plot_panc8_full(cl_ids, cl_data)
  save_panc8_hierarchy(draw_panc8_hierarchy(tab("cl_hierarchy_display_nodes"),
                                           tab("cl_hierarchy_display_edges")))
  plot_panc8_lin(as.matrix(tab("cl_similarity_lin", row.names = 1)))
  message("Drawing marker enrichment, concordance and sensitivity...")
  plot_panc8_enrichment(cc)
  plot_panc8_beta(be)
  plot_panc8_concordance(tab("exploratory_marker_cl_annotation"))
  plot_panc8_sensitivity(tab("sensitivity_summary"))
}

## ===========================================================================
## 1. Load Cell Ontology and panc8
## ===========================================================================
message("1/6 Loading Cell Ontology and panc8...")


load_obo <- function(date, path) {
  if (!file.exists(path)) CLdownload(dest_file = path, release = date)
  cl <- CLload(local_obo = path, prefer_local = TRUE, release = date, verbose = FALSE)
  info <- CLversion(cl, online = FALSE)
  known <- c("2026-11-13" = "f6c5911182da822693ac55e5cc3ca240301ac93e9a0b2494e87909705c852941",
             "2026-06-08" = "7e19b4aef8e7fe7720b0c4474c6a5b8713c904ea9ab7b7d5d96f2cb28b8fc51f")
  stopifnot(identical(info$ontology_release, date))
  if (date %in% names(known)) stopifnot(info$ontology_sha256 == known[[date]])
  cl
}
obo_file <- file.path(out_dir, "cl.obo")
if (figures_only && !file.exists(obo_file)) stop("Missing archived cl.obo.")
cl_data <- load_obo(requested, obo_file)
cl_version <- CLversion(cl_data, online = FALSE)
message("Target CL ", cl_version$ontology_release, " | marker snapshot ", cl_version$marker_release,
        " | SHA-256 ", cl_version$ontology_sha256)

if (figures_only) {
  replot_panc8()
  ## Retain run_provenance.csv for the analysis that produced the archived RDS.
  src <- file.path(script_dir, "panc8_cellontools_case_study.R")
  figs <- list.files(fig_dir, pattern = "^panc8_.*[.]pdf$", full.names = TRUE)
  stopifnot(length(figs) == 14L)
  record <- data.frame(name = basename(figs), figure_md5 = unname(tools::md5sum(figs)),
                       plot_script_md5 = unname(tools::md5sum(src)),
                       analysis_script_md5 = read.csv(file.path(table_dir, "run_provenance.csv"))$script_md5)
  dir.create(file.path(out_dir, "validation"), showWarnings = FALSE)
  write.csv(record, file.path(out_dir, "validation", "figure_sources.csv"), row.names = FALSE)
  message("Replotted 14 figures from archived results: ", fig_dir)
  if (!interactive()) quit(save = "no", status = 0L)
  stop("Use Rscript for --figures-only.")
}
## The reviewed input is fixed before candidate retrieval and marker testing.
source_labels <- c(
  "acinar", "activated_stellate", "alpha", "beta", "delta", "ductal",
  "endothelial", "epsilon", "gamma", "macrophage", "mast",
  "quiescent_stellate", "schwann"
)
## Compare original queries with a tissue prefix on five labels only.
## Keep the other eight verbatim, even when the reviewed term ranks second.
prefix_labels <- c("acinar", "alpha", "beta", "delta", "gamma")
panc_terms <- data.frame(
  seurat_label = source_labels,
  query_label = ifelse(source_labels %in% prefix_labels,
                       paste("pancreatic", source_labels), source_labels),
  cl_id = c(
    "CL:0002064", "CL:0002410", "CL:0000171", "CL:0000169", "CL:0000173",
    "CL:0002079", "CL:0000115", "CL:0005019", "CL:0002275", "CL:0000235",
    "CL:0000097", "CL:0002410", "CL:0002573"
  ),
  standardization_method = "Fixed dictionary reviewed against local CL definitions",
  stringsAsFactors = FALSE
)
## Original activated/quiescent states remain in celltype; CL represents their
## shared pancreatic stellate identity. No hepatic stellate term is substituted.
## gamma is interpreted as PP/F cell in pancreas: CL:0002275's reviewed extended
## description mentions F/gamma cells; this is not a formal synonym lookup hit.

panc_terms$mapping_method <- c(
  "tissue disambiguation", "state retained separately", "pancreatic shorthand",
  "pancreatic shorthand", "pancreatic shorthand", "tissue disambiguation",
  "generic identity", "pancreatic shorthand", "contextual interpretation",
  "direct label", "generic identity", "state retained separately", "generic identity")
panc_terms$decision_rationale <- c(
  "Pancreatic source supports pancreatic acinar identity over salivary or generic acinar terms.",
  "Pancreatic stellate identity is shared. Activated remains a source state.",
  "Pancreatic endocrine alpha denotes the pancreatic A cell.",
  "Pancreatic endocrine beta denotes the type B pancreatic cell.",
  "Pancreatic endocrine delta denotes the pancreatic D cell.",
  "The ductal annotation was obtained from pancreas.",
  "No endothelial subtype is specified. Retain the broad endothelial identity.",
  "Interpret epsilon within the pancreatic endocrine compartment.",
  "The PP cell extended description includes F/gamma cells in the pancreas.",
  "The supplied term matches the canonical CL label.",
  "The original mast query retrieves the mast cell identity.",
  "Pancreatic stellate identity is shared. Quiescent remains a source state.",
  "Retain Schwann cell rather than assigning a precursor or subtype.")
panc_terms$state_preserved <- grepl("_stellate$", panc_terms$seurat_label)
panc_terms$mapping_status <- ifelse(panc_terms$state_preserved, "identity_only", "resolved")
panc_terms$review_evidence <- "Published panc8 label and tissue, linked to the archived CL definition by cl_id"
check_ids <- function(ids, cl) {
  stopifnot(all(ids %in% cl$id), !any(cl$obsolete[ids] %in% TRUE))
}
check_ids(panc_terms$cl_id, cl_data)
mapping_queries <- unique(c(panc_terms$seurat_label, panc_terms$query_label))
review_path <- file.path(review_dir, "panc8_ols_mapping_candidates.rds")
if (review_only) {
  version_online <- CLversion(cl_data, online = TRUE)
  print(version_online)
  stopifnot(!is.na(version_online$ols_release), !is.na(version_online$latest_release))
  candidates <- CLmap(mapping_queries, returnType = "all", max_results = 10L,
                      clData = cl_data, source = "ols")
  audit <- attr(candidates, "candidate_audit")
  stopifnot(is.data.frame(audit), nrow(audit) > 0, all(mapping_queries %in% candidates$query_original))
  if (any(candidates$match_status == "api_error")) stop("OLS retrieval incomplete. Existing archive retained.")
  saveRDS(candidates, review_path)
  write.csv(candidates, file.path(review_dir, "panc8_ols_mapping_candidates.csv"), row.names = FALSE)
  write.csv(audit, file.path(review_dir, "panc8_ols_candidate_audit.csv"), row.names = FALSE)
  write.csv(data.frame(retrieved_utc = format(Sys.time(), tz = "UTC", usetz = TRUE),
                       package_version = version_online$package_version,
                       latest_release = version_online$latest_release,
                       ols_release = version_online$ols_release, target_release = requested,
                       target_sha256 = version_online$ontology_sha256,
                       n_queries = length(mapping_queries), max_results = 10L),
            file.path(review_dir, "panc8_ols_version.csv"), row.names = FALSE)
  print(table(candidates$match_status))
  message("Candidate snapshot complete. Reviewed identities unchanged.")
  if (!interactive()) quit(save = "no", status = 0L)
  stop("Use Rscript for --review-only.")
}

## panc_raw: original SeuratData distribution, reloaded on every run.
panc_raw <- LoadData("panc8")
DefaultAssay(panc_raw) <- "RNA"
input_metadata <- panc_raw[[]]
input_cells <- colnames(panc_raw)
save_tab(data.frame(cell = input_cells, input_metadata), "panc8_input_metadata.csv")
panc_raw[["percent.mt"]] <- PercentageFeatureSet(panc_raw, pattern = "^MT-")

qc_df <- rbind(
  data.frame(tech = panc_raw$tech, metric = "Detected genes", value = panc_raw$nFeature_RNA),
  data.frame(tech = panc_raw$tech, metric = "RNA total (platform-dependent)", value = panc_raw$nCount_RNA),
  data.frame(tech = panc_raw$tech, metric = "% mitochondrial", value = panc_raw$percent.mt)
)
plot_panc8_qc(qc_df)

cell_counts <- as.data.frame(table(panc_raw$celltype))
colnames(cell_counts) <- c("seurat_label", "n_cells")
cell_counts$seurat_label <- as.character(cell_counts$seurat_label)
cell_counts <- cell_counts[order(-cell_counts$n_cells), ]
save_tab(cell_counts, "panc8_seurat_annotation_counts.csv")
save_tab(as.data.frame(table(celltype = panc_raw$celltype, tech = panc_raw$tech)),
         "panc8_annotation_by_technology.csv")
save_tab(as.data.frame(table(celltype = panc_raw$celltype, replicate = panc_raw$replicate)),
         "panc8_annotation_by_replicate.csv")


qc_by_tech <- do.call(rbind, lapply(split(qc_df, list(qc_df$tech, qc_df$metric)), function(d) {
  data.frame(tech = d$tech[1], metric = d$metric[1], n_cells = nrow(d),
             median = median(d$value), q25 = unname(quantile(d$value, 0.25)),
             q75 = unname(quantile(d$value, 0.75)), removed = 0L)
}))
save_tab(qc_by_tech, "panc8_qc_by_technology.csv")
## panc_final: calculate preprocessing and both embeddings anew.
normalization_scale_factor <- 10000
n_variable_features <- 2000L
pca_dims <- 1:30
integration_reference <- "indrop"

panc_final <- NormalizeData(panc_raw, normalization.method = "LogNormalize",
                            scale.factor = normalization_scale_factor, verbose = FALSE)
panc_final <- FindVariableFeatures(panc_final, selection.method = "vst",
                                   nfeatures = n_variable_features, verbose = FALSE)
panc_final <- ScaleData(panc_final, features = VariableFeatures(panc_final), verbose = FALSE)
panc_final <- RunPCA(panc_final, npcs = max(pca_dims), seed.use = 42, verbose = FALSE)
panc_final <- RunUMAP(panc_final, dims = pca_dims, seed.use = 42, verbose = FALSE,
                      reduction.name = "umap.unintegrated", reduction.key = "uUMAP_")
unintegrated_umap <- panc_final[["umap.unintegrated"]]

plot_panc8_umap(panc_final, "umap.unintegrated", "celltype", "Seurat annotations before RPCA",
                "panc8_umap_unintegrated_annotations.pdf")
plot_panc8_umap(panc_final, "umap.unintegrated", "tech", "panc8 (technology, before RPCA)",
                "panc8_umap_unintegrated_technology.pdf")

## Integrate by technology using reciprocal PCA anchors. The RNA assay retains
## its original expression; integrated values are used only for PCA and UMAP.
panc_list <- SplitObject(panc_final, split.by = "tech")
for (i in seq_along(panc_list)) {
  panc_list[[i]] <- NormalizeData(panc_list[[i]], scale.factor = normalization_scale_factor,
                                 verbose = FALSE)
  panc_list[[i]] <- FindVariableFeatures(panc_list[[i]], selection.method = "vst",
                                        nfeatures = n_variable_features, verbose = FALSE)
}
integration_features <- SelectIntegrationFeatures(panc_list, nfeatures = n_variable_features)
for (i in seq_along(panc_list)) {
  panc_list[[i]] <- ScaleData(panc_list[[i]], features = integration_features, verbose = FALSE)
  panc_list[[i]] <- RunPCA(panc_list[[i]], features = integration_features,
                          npcs = max(pca_dims), seed.use = 42, verbose = FALSE)
}
reference_index <- match(integration_reference, names(panc_list))
stopifnot(!is.na(reference_index))
panc_anchors <- FindIntegrationAnchors(
  object.list = panc_list, anchor.features = integration_features,
  reduction = "rpca", reference = reference_index, dims = pca_dims
)
panc_final <- IntegrateData(anchorset = panc_anchors, dims = pca_dims)
DefaultAssay(panc_final) <- "integrated"
panc_final <- ScaleData(panc_final, verbose = FALSE)
panc_final <- RunPCA(panc_final, npcs = max(pca_dims), seed.use = 42, verbose = FALSE)
panc_final <- RunUMAP(panc_final, dims = pca_dims, seed.use = 42, verbose = FALSE)
panc_final[["umap.unintegrated"]] <- unintegrated_umap
DefaultAssay(panc_final) <- "RNA"
## Seurat v5 can retain separate RNA layers after merging the technology objects.
if (inherits(panc_final[["RNA"]], "Assay5")) {
  panc_final <- JoinLayers(panc_final, assay = "RNA")
}
## Keep the published metadata exactly, including factor levels, after merging.
panc_final <- AddMetaData(panc_final, metadata = input_metadata)
Idents(panc_final) <- panc_final$celltype
stopifnot(setequal(input_cells, colnames(panc_final)))
embedding <- function(key) Embeddings(panc_final, reduction = key)[input_cells, , drop = FALSE]
save_tab(data.frame(cell = input_cells, embedding("umap.unintegrated"), embedding("umap")),
         "panc8_umap_coordinates.csv")
rm(panc_list, panc_anchors, unintegrated_umap, panc_raw)
invisible(gc())

plot_panc8_umap(panc_final, "umap", "celltype", "panc8 (Seurat annotations)",
                "panc8_umap_seurat_annotations.pdf")
plot_panc8_umap(panc_final, "umap", "tech", "panc8 (technology, after RPCA)",
                "panc8_umap_technology.pdf")

## ===========================================================================
## 2. Standardize Seurat annotations to Cell Ontology
## ===========================================================================
message("2/6 Standardizing panc8 annotations to Cell Ontology...")


seurat_labels <- sort(unique(as.character(panc_final$celltype)))
stopifnot(!anyDuplicated(panc_terms$seurat_label), setequal(seurat_labels, panc_terms$seurat_label))
label_lookup <- CLsearchLabel(seurat_labels, cl_data, exact_match = TRUE)
save_tab(label_lookup, "panc8_original_label_exact_lookup.csv")
panc_terms$exact_match <- panc_terms$seurat_label %in% label_lookup$pattern
## Optional manual session: CLmapInteractive("pancreatic gamma", n_candidates = 10,
##   clData = cl_data, source = "auto"). Review choices separately from this replay.
## The candidate snapshot is supplementary evidence. The dictionary predates this run.
has_review <- file.exists(review_path)
snapshot <- if (has_review) readRDS(review_path) else NULL
if (has_review) {
  stopifnot(setequal(mapping_queries, snapshot$query_original),
            all(snapshot$ontology_release == requested),
            identical(attr(snapshot, "ontology_sha256"), cl_version$ontology_sha256))
}
panc_terms$cl_label <- unname(CLid2label(panc_terms$cl_id, cl_data, strict = TRUE))

## CLdepth() is the number of distinct proper CL ancestors, NOT graph-hop depth.
panc_terms$cl_depth <- unname(CLdepth(panc_terms$cl_id, cl_data))
anc <- CLancestors(panc_terms$cl_id, cl_data)
des <- CLdescendants(panc_terms$cl_id, cl_data)
panc_terms$n_ancestors <- lengths(anc)[panc_terms$cl_id]
panc_terms$n_descendants <- lengths(des)[panc_terms$cl_id]
panc_terms$n_cells <- cell_counts$n_cells[match(panc_terms$seurat_label, cell_counts$seurat_label)]
panc_terms$ontology_release <- attr(cl_data, "ontology_release")

decisions <- do.call(rbind, lapply(seq_len(nrow(panc_terms)), function(i) {
  x <- panc_terms[i, ]
  hits <- function(query) {
    if (!has_review) return(NULL)
    snapshot[snapshot$query_original == query & !is.na(snapshot$cl_id), , drop = FALSE]
  }
  raw <- hits(x$seurat_label)
  expanded <- hits(x$query_label)
  position <- function(h) if (is.null(h)) NA_integer_ else h$rank[match(x$cl_id, h$cl_id)]
  other <- setdiff(unique(c(raw$cl_id, expanded$cl_id)), x$cl_id)
  data.frame(x, candidate_archive = has_review,
             original_candidate_count = if (has_review) nrow(raw) else NA_integer_,
             original_rank = position(raw), expanded_rank = position(expanded),
             alternative_candidates = paste(other, collapse = " | "))
}))
save_tab(decisions, "panc8_mapping_decisions.csv")
unresolved <- is.na(decisions$cl_id) | decisions$mapping_status == "unresolved"
save_tab(decisions[unresolved, , drop = FALSE], "panc8_unresolved_mappings.csv")
## Count reviewed IDs among CLmap candidates. These ranks describe retrieval,
## independently of the reviewed identities used in downstream analyses.
rank_hits <- function(ranks, k) if (has_review) sum(ranks <= k, na.rm = TRUE) else NA_integer_
save_tab(data.frame(original_labels = nrow(decisions), direct_exact = sum(decisions$exact_match),
                    no_direct_hit = sum(!decisions$exact_match),
                    no_raw_ols_hit = sum(decisions$original_candidate_count == 0),
                    multiple_raw_ols_hits = sum(decisions$original_candidate_count > 1),
                    identity_mapped = sum(!unresolved), distinct_ids = length(unique(decisions$cl_id)),
                    state_retained_separately = sum(decisions$state_preserved),
                    unresolved_identity = sum(unresolved),
                    prefixed_labels = sum(decisions$query_label != decisions$seurat_label),
                    original_top1 = rank_hits(decisions$original_rank, 1L),
                    original_top2 = rank_hits(decisions$original_rank, 2L),
                    original_top10 = rank_hits(decisions$original_rank, 10L),
                    expanded_top1 = rank_hits(decisions$expanded_rank, 1L),
                    expanded_top2 = rank_hits(decisions$expanded_rank, 2L),
                    expanded_top10 = rank_hits(decisions$expanded_rank, 10L)), "panc8_mapping_summary.csv")
save_tab(panc_terms, "panc8_reviewed_cl_dictionary.csv")
save_tab(CLsearchLabel(unique(panc_terms$cl_label), cl_data, exact_match = TRUE),
         "panc8_canonical_label_exact_lookup.csv")

## Export the actual fixed-release definitions used to review the dictionary.
obo_lines <- readLines(obo_file, warn = FALSE, encoding = "UTF-8")
definition_ids <- unique(c(panc_terms$cl_id, "CL:0008024", "CL:1001433"))
definition_evidence <- do.call(rbind, lapply(definition_ids, function(id) {
  first <- match(paste0("id: ", id), obo_lines)
  if (is.na(first)) stop("OBO definition missing for ", id)
  next_stanza <- which(seq_along(obo_lines) > first & grepl("^\\[", obo_lines))[1]
  last <- if (is.na(next_stanza)) length(obo_lines) else next_stanza - 1L
  block <- obo_lines[first:last]
  data.frame(cl_id = id, cl_label = unname(CLid2label(id, cl_data)),
    definition = paste(sub("^def: ", "", grep("^def: ", block, value = TRUE)), collapse = " | "),
    synonyms = paste(sub("^synonym: ", "", grep("^synonym: ", block, value = TRUE)), collapse = " | "),
    extended_description = paste(grep("^property_value: .*description", block, value = TRUE), collapse = " | "),
    ontology_release = attr(cl_data, "ontology_release"))
}))
save_tab(definition_evidence, "panc8_cl_definition_evidence.csv")
rm(obo_lines)

id_by_label <- setNames(panc_terms$cl_id, panc_terms$seurat_label)
panc_final$cellontools_cl_id <- unname(id_by_label[as.character(panc_final$celltype)])
panc_final$cellontools_cl_label <- unname(CLid2label(panc_final$cellontools_cl_id, cl_data))
panc_final$cellontools_cl_depth <- panc_terms$cl_depth[match(panc_final$celltype, panc_terms$seurat_label)]
plot_panc8_umap(panc_final, "umap", "cellontools_cl_label", "panc8 (Cell Ontology)",
                "panc8_umap_cell_ontology.pdf")

## ===========================================================================
## 3. Explore ontology relationships among panc8 annotations
## ===========================================================================
message("3/6 Exploring Cell Ontology relationships...")

## The two stellate states share one CL ID: use unique terms for the DAG/matrix.
cl_ids <- unique(panc_terms$cl_id)
hier <- CLhierarchy(ids = cl_ids, clData = cl_data, include_ancestors = TRUE, max_hops = NULL)
save_tab(hier$nodes, "panc8_cl_hierarchy_nodes.csv")
save_tab(hier$edges, "panc8_cl_hierarchy_edges.csv")
plot_panc8_full(cl_ids, cl_data)

suppressPackageStartupMessages({
  library(ggraph)
  library(igraph)
})

plot_panc_hierarchy <- function(panc_terms, cl_data) {
  hierarchy <- CLhierarchy(unique(panc_terms$cl_id), cl_data,
                           include_ancestors = TRUE, max_hops = NULL)
  all_nodes <- subset(hierarchy$nodes, grepl("^CL:", id) & !is.na(label))
  all_edges <- subset(hierarchy$edges, from %in% all_nodes$id & to %in% all_nodes$id)
  all_edges <- all_edges[order(all_edges$from, all_edges$to), ]
  full_graph <- igraph::graph_from_data_frame(all_edges, vertices = all_nodes, directed = TRUE)
  query_ids <- all_nodes$id[all_nodes$is_query]
  anchor_ids <- intersect(c("CL:0000000", "CL:0008024", "CL:1001433"), all_nodes$id)
  keep_ids <- unique(c(query_ids, anchor_ids))
  ## Preserve actual direct edges along paths to root/endocrine/exocrine anchors.
  ## Also connect anchors to the root; do not invent shortcut ontology edges.
  for (query_id in unique(c(query_ids, anchor_ids))) {
    for (anchor_id in anchor_ids) {
      if (!is.finite(igraph::distances(full_graph, v = query_id, to = anchor_id, mode = "out")[1, 1])) next
      vertex_path <- igraph::shortest_paths(full_graph, from = query_id, to = anchor_id,
                                            mode = "out", output = "vpath")$vpath[[1]]
      keep_ids <- unique(c(keep_ids, igraph::as_ids(vertex_path)))
    }
  }
  nodes <- all_nodes[all_nodes$id %in% keep_ids, ]
  edges <- subset(all_edges, from %in% keep_ids & to %in% keep_ids)
  nodes$plot_label <- ifelse(nodes$is_query,
                             paste0(wrap_label(nodes$label, 28), "\n", nodes$id), wrap_label(nodes$label, 25))
  nodes$node_class <- factor(ifelse(nodes$is_query, "Reviewed panc8 terms", "Ontology ancestors"),
                             levels = c("Ontology ancestors", "Reviewed panc8 terms"))
  save_tab(nodes, "panc8_cl_hierarchy_display_nodes.csv")
  save_tab(edges, "panc8_cl_hierarchy_display_edges.csv")
  draw_panc8_hierarchy(nodes, edges)
}

p_hierarchy <- plot_panc_hierarchy(panc_terms, cl_data)
save_panc8_hierarchy(p_hierarchy)

suppressPackageStartupMessages({ library(pheatmap) })
ic <- ontologySimilarity::descendants_IC(cl_data)
sim_lin <- CLsimilarityMatrix(cl_ids, clData = cl_data, method = "lin",
                              information_content = ic, verbose = FALSE)
save_tab(as.data.frame(sim_lin), "panc8_cl_similarity_lin.csv", row.names = TRUE)
plot_panc8_lin(sim_lin)

common_ids <- CLcommonAncestor(c("CL:0000171", "CL:0000169"), cl_data, most_specific = TRUE)
save_tab(data.frame(cl_id = common_ids, cl_label = unname(CLid2label(common_ids, cl_data))),
         "panc8_alpha_beta_common_ancestors.csv")
save_tab(data.frame(id1 = "CL:0000171", id2 = "CL:0000169",
  resnik = CLsimilarity("CL:0000171", "CL:0000169", cl_data, method = "resnik", information_content = ic)),
  "panc8_alpha_beta_resnik_similarity.csv")

## ===========================================================================
## 4. Roll panc8 annotations to a coarser ontology resolution
## ===========================================================================
message("4/6 Rolling up panc8 annotations...")

## Scope the roll-up to pancreatic epithelium. Other lineages remain unchanged;
## mixing them into the same greedy search can select overly general ancestors.
epithelial_labels <- c("alpha", "beta", "delta", "gamma", "epsilon", "acinar", "ductal")
rollup_ids <- unique(panc_terms$cl_id[panc_terms$seurat_label %in% epithelial_labels])
retained_ids <- setdiff(cl_ids, rollup_ids)
resolution_suggestion <- CLsuggestResolution(
  rollup_ids, cl_data, target_groups = 2L,
  max_candidate_ancestor_count_values = 5:15, verbose = FALSE
)
resolution_scan <- do.call(rbind, lapply(resolution_suggestion$all_candidates, function(candidate) {
  data.frame(min_group_size = candidate$min_group_size,
    max_candidate_ancestor_count = if (is.null(candidate$max_candidate_ancestor_count)) NA_integer_ else candidate$max_candidate_ancestor_count,
    n_groups = candidate$n_groups, n_rolled = candidate$n_rolled,
    compression_ratio = candidate$compression_ratio, deviation = candidate$deviation,
    error = if (is.null(candidate$error)) NA_character_ else candidate$error)
}))
save_tab(resolution_scan, "panc8_rollup_resolution_scan.csv")

## Parameters refer to distinct input terms and CL ancestor counts, not cells
## or graph-hop depth. The cap 10 retains the pancreatic endocrine ancestor.
rollup_min_group_size <- 2L
rollup_max_candidate_ancestor_count <- 10L
inspection_configs <- data.frame(min_group_size = c(1L, rep(2L, 5)),
                                  max_candidate_ancestor_count = c(10L, 8:12))
rollup_inspection <- do.call(rbind, lapply(seq_len(nrow(inspection_configs)), function(i) {
  config <- inspection_configs[i, ]
  output <- CLrollup(rollup_ids, cl_data, min_group_size = config$min_group_size,
                     max_candidate_ancestor_count = config$max_candidate_ancestor_count, verbose = FALSE)$mapping
  output$min_group_size <- config$min_group_size
  output$max_candidate_ancestor_count <- config$max_candidate_ancestor_count
  output
}))
save_tab(rollup_inspection, "panc8_rollup_mapping_inspection.csv")

rollup_result <- CLrollup(rollup_ids, cl_data, min_group_size = rollup_min_group_size,
                         max_candidate_ancestor_count = rollup_max_candidate_ancestor_count, verbose = FALSE)
retained_mapping <- data.frame(original_id = retained_ids,
  original_label = unname(CLid2label(retained_ids, cl_data, strict = TRUE)),
  rolled_id = retained_ids, rolled_label = unname(CLid2label(retained_ids, cl_data, strict = TRUE)), was_rolled = FALSE)
unique_mapping <- rbind(rollup_result$mapping, retained_mapping)
## Expand the unique CL mapping back to all original labels, including both states.
rollup_mapping <- unique_mapping[match(panc_terms$cl_id, unique_mapping$original_id), ]
rollup_mapping$seurat_label <- panc_terms$seurat_label
rollup_mapping$n_cells <- panc_terms$n_cells
rollup_mapping <- rollup_mapping[, c("seurat_label", "n_cells", "original_id", "original_label",
                                     "rolled_id", "rolled_label", "was_rolled")]
save_tab(rollup_mapping, "panc8_cell_ontology_rollup.csv")

rollup_id_by_id <- setNames(unique_mapping$rolled_id, unique_mapping$original_id)
rollup_by_id <- setNames(unique_mapping$rolled_label, unique_mapping$original_id)
panc_final$cellontools_rollup_id <- unname(rollup_id_by_id[panc_final$cellontools_cl_id])
panc_final$cellontools_rollup_label <- unname(rollup_by_id[panc_final$cellontools_cl_id])
rollup_counts <- as.data.frame(table(panc_final$cellontools_rollup_label))
names(rollup_counts) <- c("rolled_label", "n_cells")
save_tab(rollup_counts, "panc8_rollup_counts.csv")
n_rollup_groups <- length(unique(panc_final$cellontools_rollup_label))
plot_panc8_umap(panc_final, "umap", "cellontools_rollup_label",
                sprintf("CellOnTools roll-up (%d groups)", n_rollup_groups),
                "panc8_umap_cell_ontology_rollup.pdf")


## Test entire mappings after alignment by original ID. Restricted runs preserve
## the other five identities. Unrestricted runs let all unique IDs compete.
roll_map <- function(ids, cl, cap = 10L) {
  m <- CLrollup(ids, cl, min_group_size = 2L,
                max_candidate_ancestor_count = cap, verbose = FALSE)$mapping
  stopifnot(!anyDuplicated(m$original_id), setequal(m$original_id, ids))
  setNames(m$rolled_id, m$original_id)
}
extend_map <- function(m) {
  full <- setNames(cl_ids, cl_ids)
  full[names(m)] <- m
  full
}
scoped <- rollup_id_by_id[cl_ids]
unrestricted <- roll_map(cl_ids, cl_data)[cl_ids]
scope_comparison <- data.frame(original_id = cl_ids,
  original_label = unname(CLid2label(cl_ids, cl_data)),
  scoped_id = unname(scoped), scoped_label = unname(CLid2label(scoped, cl_data)),
  unrestricted_id = unname(unrestricted),
  unrestricted_label = unname(CLid2label(unrestricted, cl_data)),
  changed = unname(scoped != unrestricted))
save_tab(scope_comparison, "panc8_rollup_unrestricted_vs_scoped.csv")
set.seed(42)
stability <- do.call(rbind, lapply(c("scoped", "unrestricted"), function(scope) {
  ids <- if (scope == "scoped") rollup_ids else cl_ids
  orders <- c(list(original = ids, reversed = rev(ids)),
              setNames(replicate(20, sample(ids), simplify = FALSE), paste0("shuffle_", 1:20)))
  reference <- if (scope == "scoped") scoped else unrestricted
  do.call(rbind, lapply(8:12, function(cap) {
    baseline <- extend_map(roll_map(ids, cl_data, cap))
    do.call(rbind, lapply(names(orders), function(test) {
      m <- extend_map(roll_map(orders[[test]], cl_data, cap))
      data.frame(scope = scope, cap = cap, test = test, input_order = paste(orders[[test]], collapse = "|"),
                 n_groups = length(unique(m)), changed_vs_original = sum(m != baseline),
                 changed_vs_cap10 = sum(m != reference),
                 changed_ids_vs_cap10 = paste(cl_ids[m != reference], collapse = "|"),
                 mapping = paste(paste(names(m), m, sep = "="), collapse = "|"))
    }))
  }))
}))
save_tab(stability, "panc8_rollup_order_stability.csv")
save_tab(subset(stability, test == "original"), "panc8_rollup_parameter_stability.csv")
stopifnot(all(stability$changed_vs_original == 0L))
## ===========================================================================
## 5. Check standardized labels with marker enrichment
## ===========================================================================
message("5/6 Finding panc8 markers and running CL enrichment...")

suppressPackageStartupMessages({
  library(clusterProfiler)
  library(enrichplot)
})

marker_db <- CLmarkers("human", check_unique = FALSE, clData = cl_data, unresolved = "error")
save_tab(attr(marker_db, "term_audit"), "panc8_marker_term_audit.csv")
marker_symbols <- unique(marker_db$marker_symbol)
DefaultAssay(panc_final) <- "RNA"
Idents(panc_final) <- panc_final$celltype
## Same marker parameters and ordering as PBMC3K; all tests run anew.
all_markers <- FindAllMarkers(panc_final, assay = "RNA", slot = "data", only.pos = TRUE,
                              test.use = "wilcox", return.thresh = 0.01,
                              min.pct = 0.25, logfc.threshold = 0.25, verbose = FALSE)
lfc_col <- intersect(c("avg_log2FC", "avg_logFC"), colnames(all_markers))[1]
if (is.na(lfc_col)) stop("Could not find a Seurat marker fold-change column.")
stopifnot(setequal(as.character(all_markers$cluster), seurat_labels))
all_markers <- all_markers[order(all_markers$cluster, all_markers$p_val_adj, -all_markers[[lfc_col]]), ]
top_markers <- do.call(rbind, lapply(split(all_markers, all_markers$cluster), function(x) {
  x <- x[order(x$p_val_adj, -x[[lfc_col]]), ]
  utils::head(x, 25)
}))
save_tab(all_markers, "panc8_all_seurat_markers.csv")
save_tab(top_markers, "panc8_top25_seurat_markers.csv")
gene_clusters <- split(top_markers$gene, top_markers$cluster)
marker_coverage <- do.call(rbind, lapply(seurat_labels, function(label) {
  genes <- gene_clusters[[label]]
  data.frame(seurat_label = label, n_markers = length(genes),
             n_mapped = sum(genes %in% marker_db$marker_symbol))
}))
save_tab(marker_coverage, "panc8_marker_input_coverage.csv")
gene_clusters <- gene_clusters[lengths(gene_clusters) > 0L]


compare_groups <- function(genes, cl, background = NULL) {
  CLcompareCluster(genes, geneType = "symbol", species = "human",
                   universe = background, pvalueCutoff = 0.05, pAdjustMethod = "BH",
                   qvalueCutoff = 0.2, clData = cl, unresolved = "error")
}
enrich_one <- function(genes, cl, background = NULL) {
  CLenricher(genes, geneType = "symbol", species = "human", universe = background,
             pvalueCutoff = 0.05, pAdjustMethod = "BH", qvalueCutoff = 0.2,
             clData = cl, unresolved = "error")
}
compare_res <- compare_groups(gene_clusters, cl_data)
compare_df <- as.data.frame(compare_res)
save_tab(compare_df, "panc8_marker_enrichment_by_annotation.csv")
if (nrow(compare_df) == 0L) stop("CLcompareCluster returned no enriched Cell Ontology terms.")
top_terms <- do.call(rbind, lapply(split(compare_df, compare_df$Cluster), function(x) {
  x <- x[order(x$p.adjust, x$pvalue), ]
  utils::head(x[, c("Cluster", "ID", "Description", "p.adjust")], 3)
}))
save_tab(top_terms, "panc8_top_marker_enriched_cl_terms.csv")

plot_panc8_enrichment(compare_res)

beta_enr <- enrich_one(gene_clusters[["beta"]], cl_data)
beta_enr_df <- if (is.null(beta_enr)) data.frame() else as.data.frame(beta_enr)
save_tab(beta_enr_df, "panc8_beta_marker_enrichment.csv")
if (nrow(beta_enr_df)) plot_panc8_beta(beta_enr)

## ===========================================================================
## 6. Exploratory marker-to-CL concordance summary
## ===========================================================================
message("6/6 Summarizing marker-to-CL concordance...")

## Reproduce the PBMC3K heuristic. CLdepth counts proper CL ancestors; it is not
## graph-hop depth, and counts should not rank unrelated branches globally.
## Published labels define marker groups, so this is not an independent de novo
## classifier or annotation-accuracy benchmark. If the best adjusted P is zero,
## its ten-fold range includes only zero-valued candidates (numerical underflow).

## Compute both ranks independently of the dictionary. Preserve enrichment row
## order as the final tie-breaker so the original manuscript rule is reproducible.
rank_terms <- function(df, cl) {
  stopifnot(nrow(df) > 0, all(is.finite(df$p.adjust)), all(is.finite(df$pvalue)))
  df$Cluster <- as.character(df$Cluster)
  df$source_row <- seq_len(nrow(df))
  df$cl_depth <- unname(CLdepth(df$ID, cl))
  stopifnot(!anyNA(df$cl_depth))
  do.call(rbind, lapply(split(df, df$Cluster), function(x) {
    x$within_tenfold <- x$p.adjust <= 10 * min(x$p.adjust)
    x$significance_rank <- order(order(x$p.adjust, x$pvalue, x$source_row))
    x$heuristic_rank <- NA_integer_
    y <- x[x$within_tenfold, ]
    x$heuristic_rank[x$within_tenfold] <- order(order(-y$cl_depth, y$p.adjust, y$pvalue, y$source_row))
    x
  }))
}
summarize_annotation <- function(ranked, method, cl, info) {
  rank_name <- switch(method, exploratory = "heuristic_rank", pure_significance = "significance_rank")
  selected <- ranked[which(ranked[[rank_name]] == 1L),
                     c("Cluster", "ID", "Description", "p.adjust", "cl_depth"), drop = FALSE]
  stopifnot(!anyDuplicated(selected$Cluster))
  selected$Cluster <- as.character(selected$Cluster)
  selected <- selected[match(panc_terms$seurat_label, selected$Cluster), , drop = FALSE]
  selected$seurat_label <- panc_terms$seurat_label
  selected$n_cells <- panc_terms$n_cells
  selected$standardized_id <- panc_terms$cl_id
  selected$standardized_label <- panc_terms$cl_label
  selected$lin_to_standardized <- mapply(function(a, b) {
    if (is.na(a) || !a %in% cl$id || !b %in% cl$id) return(NA_real_)
    CLsimilarity(a, b, cl, method = "lin", information_content = info)
  }, selected$ID, selected$standardized_id)

  selected$relationship <- mapply(function(a, b) {
    if (is.na(a)) return("no_enrichment")
    if (a == b) return("exact")
    if (a %in% CLancestors(b, cl)[[1]]) return("ancestor")
    if (b %in% CLancestors(a, cl)[[1]]) return("descendant")
    "other"
  }, selected$ID, selected$standardized_id)
  selected$same_lineage <- selected$relationship %in% c("exact", "ancestor", "descendant")
  selected <- selected[, c("seurat_label", "n_cells", "ID", "Description", "p.adjust", "cl_depth",
                           "standardized_id", "standardized_label", "lin_to_standardized",
                           "relationship", "same_lineage")]
  names(selected)[3:4] <- c("cl_id", "cl_term")
  selected$standardized_label <- unname(CLid2label(selected$standardized_id, cl))
  selected$method <- method
  rownames(selected) <- NULL
  selected
}
methods_used <- c("exploratory", "pure_significance")
concordance <- function(x) {
  data.frame(method = x$method[1], n_groups = nrow(x), n_with_enrichment = sum(!is.na(x$cl_id)),
             exact_matches = sum(x$relationship == "exact"),
             ancestor_descendant_comparable = sum(x$same_lineage),
             median_lin = median(x$lin_to_standardized, na.rm = TRUE))
}
ranked <- rank_terms(compare_df, cl_data)
save_tab(ranked, "panc8_representative_term_candidates.csv")
annotation <- summarize_annotation(ranked, "exploratory", cl_data, ic)
primary_annotation <- summarize_annotation(ranked, "pure_significance", cl_data, ic)
save_tab(annotation, "panc8_exploratory_marker_cl_annotation.csv")
save_tab(primary_annotation, "panc8_primary_top_term_concordance.csv")
method_comparison <- data.frame(seurat_label = annotation$seurat_label,
  exploratory_id = annotation$cl_id, pure_significance_id = primary_annotation$cl_id,
  different = annotation$cl_id != primary_annotation$cl_id,
  exploratory_lin = annotation$lin_to_standardized, pure_significance_lin = primary_annotation$lin_to_standardized)
save_tab(method_comparison, "panc8_selection_rule_comparison.csv")
plot_panc8_concordance(annotation)


concordance_summary <- rbind(concordance(annotation), concordance(primary_annotation))
save_tab(concordance_summary, "panc8_concordance_summary.csv")

## Detected genes are positive in at least one input cell. For the eligible
## background replicate the group-specific Seurat filters BEFORE the P cutoff.
## FoldChange uses the same normalized data, base and rounded detection rates.
message("6/6 Computing marker-length and background sensitivity...")
rna <- panc_final[["RNA"]]
detected <- rownames(rna)[Matrix::rowSums(LayerData(rna, layer = "counts") > 0) > 0]
eligible <- setNames(lapply(seurat_labels, function(label) {
  inside <- colnames(panc_final)[as.character(panc_final$celltype) == label]
  fc <- Seurat::FoldChange(rna, cells.1 = inside, cells.2 = setdiff(colnames(panc_final), inside),
                           slot = "data", base = 2, pseudocount.use = 1)
  genes <- rownames(fc)[pmax(fc$pct.1, fc$pct.2) >= 0.25 & fc[[1]] >= 0.25]
  stopifnot(all(all_markers$gene[as.character(all_markers$cluster) == label] %in% genes))
  genes
}), seurat_labels)
backgrounds <- list(database = marker_symbols, detected = detected, eligible = eligible, assay = rownames(rna))
saveRDS(backgrounds, file.path(out_dir, "panc8_marker_backgrounds.rds"))
save_tab(do.call(rbind, lapply(names(backgrounds), function(bg) {
  do.call(rbind, lapply(seurat_labels, function(label) {
    genes <- if (bg == "eligible") eligible[[label]] else backgrounds[[bg]]
    data.frame(background = bg, seurat_label = label, n_genes = length(genes),
               n_effective = length(intersect(genes, marker_symbols)))
  }))
})), "panc8_background_coverage.csv")
by_gene <- split(all_markers$gene, all_markers$cluster)
scenario_grid <- rbind(expand.grid(top_n = c(10L, 25L, 50L, 100L),
                                    background = c("database", "detected", "eligible"),
                                    stringsAsFactors = FALSE),
                       data.frame(top_n = 25L, background = "assay"))
scenarios <- lapply(seq_len(nrow(scenario_grid)), function(i) {
  bg <- scenario_grid$background[i]
  k <- scenario_grid$top_n[i]
  genes <- lapply(by_gene, head, n = k)
  message("Sensitivity: ", bg, ", top ", k)
  if (bg == "eligible") {
    ## Different one-versus-rest tests have different eligible genes.
    d <- do.call(rbind, lapply(names(genes), function(label) {
      x <- enrich_one(genes[[label]], cl_data, eligible[[label]])
      if (is.null(x) || !nrow(as.data.frame(x))) return(NULL)
      data.frame(Cluster = label, as.data.frame(x), row.names = NULL)
    }))
  } else if (bg == "database" && k == 25L) {
    d <- compare_df
  } else {
    d <- as.data.frame(compare_groups(genes, cl_data, if (bg != "database") backgrounds[[bg]] else NULL))
  }
  if (bg == "assay") save_tab(d, "panc8_marker_enrichment_assay_universe.csv")
  ranks <- rank_terms(d, cl_data)
  a <- lapply(methods_used, function(method) summarize_annotation(ranks, method, cl_data, ic))
  details <- do.call(rbind, a)
  details$input_genes <- lengths(genes)[details$seurat_label]
  details$mapped_genes <- vapply(genes, function(g) length(intersect(g, marker_symbols)), integer(1))[details$seurat_label]
  reference <- rbind(annotation, primary_annotation)
  details$changed_vs_main <- ifelse(is.na(details$cl_id), !is.na(reference$cl_id),
                                    is.na(reference$cl_id) | details$cl_id != reference$cl_id)
  summary <- do.call(rbind, lapply(a, concordance))
  summary$n_changed_vs_main <- vapply(methods_used, function(m) sum(details$changed_vs_main[details$method == m]), integer(1))
  list(summary = data.frame(top_n = k, background = bg, n_enriched = nrow(d), summary),
       detail = data.frame(top_n = k, background = bg, details),
       hits = data.frame(top_n = k, background = bg, ranks))
})
for (part in c("summary", "detail", "hits")) {
  save_tab(do.call(rbind, lapply(scenarios, "[[", part)), paste0("panc8_sensitivity_", part, ".csv"))
}
plot_panc8_sensitivity(do.call(rbind, lapply(scenarios, "[[", "summary")))
## Paired version check. Use identical groups, marker lists, and thresholds.
## Recompute graph-dependent IC and both enrichment selections for each date.
message("6/6 Comparing target and historical CL releases...")
old_date <- "2026-06-08"
old_cl <- load_obo(old_date, file.path(compare_dir, "cl-2026-06-08.obo"))
old_version <- CLversion(old_cl, online = FALSE)
check_ids(cl_ids, old_cl)
old_ic <- ontologySimilarity::descendants_IC(old_cl)
old_matrix <- CLsimilarityMatrix(cl_ids, clData = old_cl, method = "lin",
                                  information_content = old_ic, verbose = FALSE)
old_mapping <- extend_map(roll_map(rollup_ids, old_cl))
old_hits <- as.data.frame(compare_groups(gene_clusters, old_cl))
old_ranks <- rank_terms(old_hits, old_cl)
old_ann <- do.call(rbind, lapply(methods_used, function(m) summarize_annotation(old_ranks, m, old_cl, old_ic)))
current_ann <- rbind(annotation, primary_annotation)
write_version <- function(x, name) write.csv(x, file.path(compare_dir, name), row.names = FALSE)
write_version(old_hits, "historical_enrichment.csv")
write_version(old_ann, "historical_selection.csv")
write_version(data.frame(id = cl_ids, historical = unname(old_mapping), current = unname(scoped)),
              "rollup.csv")
write_version(data.frame(method = old_ann$method, label = old_ann$seurat_label,
                         historical = old_ann$cl_id, current = current_ann$cl_id,
                         historical_lin = old_ann$lin_to_standardized, current_lin = current_ann$lin_to_standardized),
              "selection.csv")
joined <- merge(old_hits, compare_df, by = c("Cluster", "ID"), all = TRUE,
                suffixes = c("_historical", "_current"))
write_version(joined, "enrichment.csv")
stopifnot(identical(sub(" .*", "", rownames(old_matrix)), cl_ids),
          identical(sub(" .*", "", rownames(sim_lin)), cl_ids),
          nrow(old_matrix) == length(cl_ids))
idx <- which(upper.tri(sim_lin), arr.ind = TRUE)
pair_diff <- data.frame(id1 = cl_ids[idx[, 1]], id2 = cl_ids[idx[, 2]],
                        historical = old_matrix[idx], current = sim_lin[idx])
pair_diff$delta <- pair_diff$current - pair_diff$historical
write_version(pair_diff, "lin_pairs.csv")
version_difference <- data.frame(
  historical = old_date, current = requested, historical_sha256 = old_version$ontology_sha256,
  current_sha256 = cl_version$ontology_sha256,
  historical_hits = nrow(old_hits), current_hits = nrow(compare_df),
  added = sum(is.na(joined$p.adjust_historical)), removed = sum(is.na(joined$p.adjust_current)),
  max_padj_change = max(abs(joined$p.adjust_historical - joined$p.adjust_current), na.rm = TRUE),
  renamed_rows = sum(joined$Description_historical != joined$Description_current, na.rm = TRUE),
  changed_selection = sum(old_ann$cl_id != current_ann$cl_id, na.rm = TRUE) +
    sum(xor(is.na(old_ann$cl_id), is.na(current_ann$cl_id))),
  changed_rollup = sum(old_mapping != scoped), changed_lin_pairs = sum(abs(pair_diff$delta) > 1e-12),
  max_abs_lin_change = max(abs(pair_diff$delta)))
write_version(version_difference, "comparison_summary.csv")
print(version_difference)
## ----------------------------------------------------------------------------
## Save the final object, run parameters, and provenance
## ----------------------------------------------------------------------------
run_summary <- data.frame(
  metric = c("cells", "RNA_genes", "technologies", "replicates", "original_labels", "unique_CL_IDs",
              "rollup_groups", "hierarchy_nodes", "hierarchy_edges", "all_marker_rows", "top_marker_rows", "enrichment_rows"),
  value = c(ncol(panc_final), nrow(panc_final[["RNA"]]), length(unique(panc_final$tech)),
             length(unique(panc_final$replicate)), nrow(panc_terms), length(cl_ids), n_rollup_groups,
             nrow(hier$nodes), nrow(hier$edges), nrow(all_markers), nrow(top_markers), nrow(compare_df))
)
save_tab(run_summary, "panc8_run_summary.csv")

run_parameters <- list(
  seed = 42L, input = 'SeuratData::LoadData("panc8"); original distribution reloaded',
  filtering = "retain distributed cells; no additional uniform QC thresholds",
  normalization = "LogNormalize", normalization_scale_factor = normalization_scale_factor,
  variable_features = n_variable_features, pca_dims = pca_dims,
  integration = "RPCA by tech", integration_reference = integration_reference,
  marker_assay = "RNA", marker_slot = "data", marker_group_by = "celltype", marker_test = "wilcox",
  only_pos = TRUE, min_pct = 0.25, logfc_threshold = 0.25, top_markers_per_group = 25L,
  marker_order = "p_val_adj ascending, fold change descending (as in PBMC3K)",
  enrichment_universe = "all genes in bundled human marker database (universe = NULL)",
  pvalue_cutoff = 0.05, qvalue_cutoff = 0.2, p_adjust_method = "BH",
  rollup_labels = epithelial_labels, rollup_min_group_size = rollup_min_group_size,
  rollup_max_candidate_ancestor_count = rollup_max_candidate_ancestor_count,

  ranking_rules = c("ascending adjusted P, raw P, source row",
                    "within 10x minimum adjusted P then decreasing ancestor count, increasing adjusted P, raw P, source row"),
  zero_minimum = "Only exact zeros enter the tenfold window",
  marker_return_threshold = 0.01, sensitivity = scenario_grid,
  detected = "positive RNA counts in at least one cell",
  eligible = "per group: max(pct.1, pct.2) >= 0.25 and positive log2FC >= 0.25 before P filtering",
  review = "Fixed dictionary, OLS candidates retained as separate evidence",
  query_prefix = "pancreatic", query_prefix_labels = prefix_labels,
  rollup_order_tests = "original, reversed, 20 permutations x 5 caps x 2 scopes"
)
run_provenance <- data.frame(
  analysis_started_utc = started_utc,
  results_computed_utc = format(Sys.time(), tz = "UTC", usetz = TRUE),
  R_version = R.version.string, CellOnTools_version = cl_version$package_version,
  release_source_commit = "0201432081c3328b2aac2716e9b5e5210c816c4f",
  build_type = "CellOnTools 0.2.1 release source",
  release_tar_sha256 = Sys.getenv("CELLONTOOLS_PATCH_SHA256"),
  Seurat_version = as.character(packageVersion("Seurat")),
  panc8_version = as.character(packageVersion("panc8.SeuratData")),
  ontology_release = cl_version$ontology_release, ontology_source = cl_version$ontology_source,
  ontology_md5 = cl_version$ontology_md5, ontology_sha256 = cl_version$ontology_sha256,
  marker_release = cl_version$marker_release,
  ols_release = if (has_review) paste(unique(snapshot$ols_release), collapse = "|") else NA_character_,
  candidate_md5 = if (has_review) unname(tools::md5sum(review_path)) else NA_character_,
  script_md5 = unname(tools::md5sum(file.path(script_dir, "panc8_cellontools_case_study.R"))),
  marker_universe = "bundled marker database (universe = NULL)"
)
save_tab(run_provenance, "run_provenance.csv")
dput(run_parameters, file = file.path(out_dir, "run_parameters.R"))
capture.output(sessionInfo(), file = file.path(out_dir, "sessionInfo.txt"))
panc_final@misc$cellontools_case_study <- list(parameters = run_parameters,
  provenance = run_provenance)

## Explicitly save the same object used for all current annotation plots/tables.
saveRDS(panc_final, file.path(out_dir, "panc8_cellontools_annotated.rds"), compress = "gzip")
print(run_summary)
print(rollup_counts)
print(concordance_summary)
message("Completed. Results saved to: ", normalizePath(out_dir, winslash = "/"))
