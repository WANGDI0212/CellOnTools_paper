## PBMC3K case study: CellOnTools 0.2.1
## Run: Rscript --vanilla pbmc3k_cellontools_case_study.R [--review-only]
## The tutorial raw object supplies QC data. The distributed pbmc3k.final
## object supplies the published annotations, normalized RNA and UMAP.
## This is a post-annotation concordance study, not a prediction benchmark.
## Default replay is offline with the archived CL files and dictionary.
## Set PBMC3K_CL_RELEASE=latest for an explicit online release lookup.
## Results: pbmc3k_results/{review,tables,figures,version_comparison}, RDS,
## sessionInfo.txt and run_parameters.R. Run validate_pbmc3k.R separately.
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
requested <- Sys.getenv("PBMC3K_CL_RELEASE", "2026-11-13")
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


base_dir <- file.path(script_dir, "pbmc3k_results")
out_dir <- if (requested == "2026-11-13") base_dir else paste0(base_dir, "_", requested)
review_dir <- file.path(out_dir, "review")
compare_dir <- file.path(out_dir, "version_comparison")
for (d in c(review_dir, compare_dir)) dir.create(d, recursive = TRUE, showWarnings = FALSE)
table_dir <- file.path(out_dir, "tables")
fig_dir   <- file.path(out_dir, "figures")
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

## ===========================================================================
## 1. Load Cell Ontology and pbmc3k
## ===========================================================================
message("1/6 Loading Cell Ontology and pbmc3k...")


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
cl_data <- load_obo(requested, obo_file)
cl_version <- CLversion(cl_data, online = FALSE)
message("Target CL ", cl_version$ontology_release, " | marker snapshot ", cl_version$marker_release,
        " | SHA-256 ", cl_version$ontology_sha256)

## The reviewed input is fixed before candidate retrieval and marker testing.
pbmc_terms <- data.frame(
  seurat_label = c(
    "B",
    "CD14+ Mono",
    "CD8 T",
    "DC",
    "FCGR3A+ Mono",
    "Memory CD4 T",
    "Naive CD4 T",
    "NK",
    "Platelet"
  ),
  query_label = c(
    "B cell",
    "CD14+ Mono",
    "CD8 T",
    "dendritic cell",
    "CD16+ mono",
    "Memory CD4 T",
    "Naive CD4 T",
    "natural killer cell",
    "Platelet"
  ),
  cl_id = c(
    "CL:0000236", # B cell, from CLmapInteractive
    "CL:0001054", # CD14-positive monocyte, selected from CLmap candidates
    "CL:0000625", # CD8-positive, alpha-beta T cell, selected from CLmap candidates
    "CL:0000451", # dendritic cell, from CLmapInteractive
    "CL:0002396", # CD14-low, CD16-positive monocyte, from CLmapInteractive
    "CL:0000897", # CD4-positive, alpha-beta memory T cell, selected from CLmap candidates
    "CL:0000895", # naive thymus-derived CD4-positive, alpha-beta T cell, from CLmap
    "CL:0000623", # natural killer cell, from CLmapInteractive
    "CL:0000233"  # platelet, from exact CLsearchLabel
  ),
  standardization_method = c(
    "CLmapInteractive",
    "CLmap",
    "CLmap",
    "CLmapInteractive",
    "CLmapInteractive",
    "CLmap",
    "CLmap",
    "CLmapInteractive",
    "CLsearchLabel"
  ),
  stringsAsFactors = FALSE
)


## Retain historical query strings separately from expanded queries.
## Extra specificity of the reviewed T-cell subtypes is an interpretation.
pbmc_terms$expanded_query <- c("B cell", "CD14-positive monocyte", "CD8-positive, alpha-beta T cell",
  "dendritic cell", "CD14-low, CD16-positive monocyte", "CD4-positive, alpha-beta memory T cell",
  "naive thymus-derived CD4-positive, alpha-beta T cell", "natural killer cell", "platelet")
pbmc_terms$decision_rationale <- c(
  "The PBMC tutorial uses B for the B-cell population. No B-cell subtype inferred.",
  "Expand Mono to monocyte and retain the CD14-positive designation.",
  "The original dictionary uses the conventional CD8-positive alpha-beta identity. The short label alone does not establish TCR class.",
  "DC denotes dendritic cell here. Keep the broad identity without a subtype.",
  "Interpret FCGR3A as CD16 in the tutorial monocyte split. CD14-low is a reviewed interpretation, not implied by FCGR3A alone.",
  "Retain the reviewed conventional CD4 memory identity. TCR class is not independently established by this label.",
  "Retain the tutorial mapping for naive CD4 T. Thymic origin and TCR class are not established by the short label.",
  "Expand the abbreviation to natural killer cell without a subtype.",
  "Direct canonical label match, ignoring capitalization.")
pbmc_terms$specificity_review <- pbmc_terms$seurat_label %in% c("CD8 T", "FCGR3A+ Mono", "Memory CD4 T", "Naive CD4 T")
pbmc_terms$mapping_status <- "reviewed"
pbmc_terms$review_evidence <- "Published Seurat group and historical dictionary, cross-checked against target CL terms"
check_ids <- function(ids, cl) {
  stopifnot(all(ids %in% cl$id), !any(cl$obsolete[ids] %in% TRUE))
}
check_ids(pbmc_terms$cl_id, cl_data)
mapping_queries <- unique(c(pbmc_terms$seurat_label, pbmc_terms$query_label, pbmc_terms$expanded_query))
review_path <- file.path(review_dir, "pbmc3k_ols_mapping_candidates.rds")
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
  write.csv(candidates, file.path(review_dir, "pbmc3k_ols_mapping_candidates.csv"), row.names = FALSE)
  write.csv(audit, file.path(review_dir, "pbmc3k_ols_candidate_audit.csv"), row.names = FALSE)
  write.csv(data.frame(retrieved_utc = format(Sys.time(), tz = "UTC", usetz = TRUE),
                       package_version = version_online$package_version,
                       latest_release = version_online$latest_release,
                       ols_release = version_online$ols_release, target_release = requested,
                       target_sha256 = version_online$ontology_sha256,
                       n_queries = length(mapping_queries), max_results = 10L),
            file.path(review_dir, "pbmc3k_ols_version.csv"), row.names = FALSE)
  print(table(candidates$match_status))
  message("Candidate snapshot complete. Reviewed identities unchanged.")
  if (!interactive()) quit(save = "no", status = 0L)
  stop("Use Rscript for --review-only.")
}


## Recompute tutorial QC from the separate unfiltered distribution.
pbmc_raw <- LoadData("pbmc3k")
DefaultAssay(pbmc_raw) <- "RNA"

pbmc_raw[["percent.mt"]] <- PercentageFeatureSet(pbmc_raw, pattern = "^MT-")

qc_df <- rbind(
  data.frame(metric = "Detected genes",  value = pbmc_raw$nFeature_RNA),
  data.frame(metric = "UMIs",            value = pbmc_raw$nCount_RNA),
  data.frame(metric = "% mitochondrial", value = pbmc_raw$percent.mt)
)
qc_cuts <- data.frame(metric = c("Detected genes", "Detected genes", "% mitochondrial"),
                      cut = c(200, 2500, 5))
save_fig(
  ggplot(qc_df, aes(value)) +
    geom_histogram(bins = 200, fill = "#4C78A8", colour = "white", linewidth = 0.1) +
    geom_vline(data = qc_cuts, aes(xintercept = cut),
               colour = "#D62728", linewidth = 0.5, linetype = "dashed") +
    facet_wrap(~ metric, scales = "free", ncol = 1) +
    labs(x = NULL, y = "Cells",
         title = "pbmc3k QC with Seurat tutorial thresholds") +
    theme_classic(base_size = 11) +
    theme(
      plot.title = element_text(hjust = 0.5, face = "bold"),
      axis.text = element_text(colour = "black"),
      axis.line = element_blank(),
      axis.ticks = element_line(colour = "black", linewidth = 0.3),
      panel.border = element_rect(colour = "black", fill = NA, linewidth = 0.3),
      panel.grid.major.y = element_line(colour = "grey90", linewidth = 0.25),
      panel.grid.major.x = element_blank(),
      panel.grid.minor = element_blank(),
      strip.background = element_rect(fill = "grey95", colour = "black", linewidth = 0.3),
      strip.text = element_text(face = "bold", colour = "black"),
      panel.spacing = unit(0.7, "lines")
    ),
  "pbmc3k_qc_distributions.pdf", width = 6, height = 7
)

## pbmc_final : processed tutorial object, used for all annotation analyses.
pbmc_final <- LoadData("pbmc3k", type = "pbmc3k.final")
DefaultAssay(pbmc_final) <- "RNA"

input_cells <- colnames(pbmc_final)
input_metadata <- pbmc_final[[]]
pass <- pbmc_raw$nFeature_RNA > 200 & pbmc_raw$nFeature_RNA < 2500 & pbmc_raw$percent.mt < 5
qc_cells <- data.frame(cell = colnames(pbmc_raw), features = pbmc_raw$nFeature_RNA,
                       UMI = pbmc_raw$nCount_RNA, percent_mt = pbmc_raw$percent.mt,
                       tutorial_pass = pass, in_final = colnames(pbmc_raw) %in% input_cells)
stopifnot(!anyNA(pass), all(qc_cells$tutorial_pass == qc_cells$in_final))
save_tab(qc_cells, "pbmc3k_qc_cells.csv")
save_tab(data.frame(raw_cells = ncol(pbmc_raw), passed = sum(pass), excluded = sum(!pass),
                    final_cells = ncol(pbmc_final)), "pbmc3k_qc_summary.csv")
save_tab(data.frame(cell = input_cells, input_metadata), "pbmc3k_input_metadata.csv")
save_tab(data.frame(cell = input_cells, Embeddings(pbmc_final, "umap")[input_cells, ]),
         "pbmc3k_umap_coordinates.csv")
rm(pbmc_raw)
## The published reference labels define groups for the concordance analysis
## below. This must not be described as an independent de novo benchmark.
Idents(pbmc_final) <- pbmc_final$seurat_annotations

if (!"percent.mt" %in% colnames(pbmc_final[[]])) {
  pbmc_final[["percent.mt"]] <- PercentageFeatureSet(pbmc_final, pattern = "^MT-")
}

cell_counts <- as.data.frame(table(pbmc_final$seurat_annotations))
colnames(cell_counts) <- c("seurat_label", "n_cells")
cell_counts$seurat_label <- as.character(cell_counts$seurat_label)
cell_counts <- cell_counts[order(-cell_counts$n_cells), ]
save_tab(cell_counts, "pbmc3k_seurat_annotation_counts.csv")

save_fig(
  DimPlot(pbmc_final, reduction = "umap", group.by = "seurat_annotations", label = TRUE,
          repel = TRUE, seed = 42, pt.size = 0.7, raster = FALSE) +
    ggtitle("PBMC3K (Seurat annotations)") +
    labs(x = "UMAP 1", y = "UMAP 2") +
    theme_classic(base_size = 11) +
    theme(
      plot.title = element_text(hjust = 0.5, face = "bold"),
      axis.text = element_text(colour = "black"),
      axis.title = element_text(colour = "black"),
      axis.line = element_blank(),
      axis.ticks = element_line(colour = "black", linewidth = 0.3),
      panel.border = element_rect(colour = "black", fill = NA, linewidth = 0.3),
      panel.grid.major = element_blank(),
      panel.grid.minor = element_blank(), 
      legend.position = "none"
    ),
  "pbmc3k_umap_seurat_annotations.pdf", width = 4, height = 4
)

## ===========================================================================
## 2. Standardize Seurat annotations to Cell Ontology
## ===========================================================================
message("2/6 Standardizing Seurat annotations to Cell Ontology...")

seurat_labels <- sort(unique(as.character(pbmc_final$seurat_annotations)))
stopifnot(!anyDuplicated(pbmc_terms$seurat_label), setequal(seurat_labels, pbmc_terms$seurat_label))
label_lookup <- CLsearchLabel(seurat_labels, cl_data, exact_match = TRUE)
save_tab(label_lookup, "pbmc3k_original_label_exact_lookup.csv")
pbmc_terms$exact_match <- pbmc_terms$seurat_label %in% label_lookup$pattern
## Optional manual session: CLmapInteractive("dendritic cell", n_candidates = 10,
##   clData = cl_data, source = "auto"). Review choices separately from this replay.
## The candidate snapshot is supplementary evidence. The dictionary predates this run.
has_review <- file.exists(review_path)
snapshot <- if (has_review) readRDS(review_path) else NULL
if (has_review) {
  stopifnot(all(mapping_queries %in% snapshot$query_original),
            all(snapshot$ontology_release == requested),
            identical(attr(snapshot, "ontology_sha256"), cl_version$ontology_sha256))
}
pbmc_terms$cl_label <- unname(CLid2label(pbmc_terms$cl_id, cl_data, strict = TRUE))

## CLdepth() is the number of distinct proper CL ancestors, NOT graph-hop depth.
pbmc_terms$cl_depth <- unname(CLdepth(pbmc_terms$cl_id, cl_data))
anc <- CLancestors(pbmc_terms$cl_id, cl_data)
des <- CLdescendants(pbmc_terms$cl_id, cl_data)
pbmc_terms$n_ancestors <- lengths(anc)[pbmc_terms$cl_id]
pbmc_terms$n_descendants <- lengths(des)[pbmc_terms$cl_id]
pbmc_terms$n_cells <- cell_counts$n_cells[match(pbmc_terms$seurat_label, cell_counts$seurat_label)]
pbmc_terms$ontology_release <- attr(cl_data, "ontology_release")

decisions <- do.call(rbind, lapply(seq_len(nrow(pbmc_terms)), function(i) {
  x <- pbmc_terms[i, ]
  hits <- function(query) {
    if (!has_review) return(NULL)
    snapshot[snapshot$query_original == query & !is.na(snapshot$cl_id), , drop = FALSE]
  }
  raw <- hits(x$seurat_label)
  historical <- hits(x$query_label)
  expanded <- hits(x$expanded_query)
  position <- function(h) if (is.null(h)) NA_integer_ else h$rank[match(x$cl_id, h$cl_id)]
  other <- setdiff(unique(c(raw$cl_id, historical$cl_id, expanded$cl_id)), x$cl_id)
  data.frame(x, candidate_archive = has_review,
             original_candidate_count = if (has_review) nrow(raw) else NA_integer_,
             original_rank = position(raw), historical_query_rank = position(historical), expanded_rank = position(expanded),
             alternative_candidates = paste(other, collapse = " | "))
}))
save_tab(decisions, "pbmc3k_mapping_decisions.csv")
unresolved <- is.na(decisions$cl_id) | decisions$mapping_status == "unresolved"
save_tab(decisions[unresolved, , drop = FALSE], "pbmc3k_unresolved_mappings.csv")
save_tab(data.frame(original_labels = nrow(decisions), direct_exact = sum(decisions$exact_match),
                    no_direct_hit = sum(!decisions$exact_match),
                    no_raw_ols_hit = sum(decisions$original_candidate_count == 0),
                    multiple_raw_ols_hits = sum(decisions$original_candidate_count > 1),
                    identity_mapped = sum(!unresolved), distinct_ids = length(unique(decisions$cl_id)),
                    specificity_flagged = sum(decisions$specificity_review),
                    unresolved_identity = sum(unresolved)), "pbmc3k_mapping_summary.csv")
save_tab(pbmc_terms, "pbmc3k_reviewed_cl_dictionary.csv")
save_tab(CLsearchLabel(unique(pbmc_terms$cl_label), cl_data, exact_match = TRUE),
         "pbmc3k_canonical_label_exact_lookup.csv")

## Export the actual fixed-release definitions used to review the dictionary.
obo_lines <- readLines(obo_file, warn = FALSE, encoding = "UTF-8")
definition_ids <- unique(c(pbmc_terms$cl_id, "CL:0000542", "CL:0000766", "CL:0000255"))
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
save_tab(definition_evidence, "pbmc3k_cl_definition_evidence.csv")
rm(obo_lines)

id_by_label <- setNames(pbmc_terms$cl_id, pbmc_terms$seurat_label)
pbmc_final$cellontools_cl_id <- unname(id_by_label[as.character(pbmc_final$seurat_annotations)])
pbmc_final$cellontools_cl_label <- unname(CLid2label(pbmc_final$cellontools_cl_id, cl_data))
pbmc_final$cellontools_cl_depth <- pbmc_terms$cl_depth[match(pbmc_final$seurat_annotations, pbmc_terms$seurat_label)]
## Draw wrapped labels at the group medians without changing the stored UMAP.
coord <- Embeddings(pbmc_final, "umap")
centres <- aggregate(data.frame(x = coord[, 1], y = coord[, 2]),
                     list(term = pbmc_final$cellontools_cl_label), median)
centres$label <- wrap_label(centres$term, 26)
pbmc_final$cellontools_cl_label_wrap <- stringr::str_wrap(
  pbmc_final$cellontools_cl_label, width = 22
)
save_fig(
  DimPlot(pbmc_final, reduction = "umap", group.by = "cellontools_cl_label_wrap", label = TRUE,
          label.size = 3.2, repel = TRUE, seed = 42, pt.size = 0.7, raster = FALSE) +
    ggtitle("PBMC3K (Cell Ontology)") +
    labs(x = "UMAP 1", y = "UMAP 2") +
    theme_classic(base_size = 11) +
    theme(
      plot.title = element_text(hjust = 0.5, face = "bold"),
      axis.text = element_text(colour = "black"),
      axis.title = element_text(colour = "black"),
      axis.line = element_blank(),
      axis.ticks = element_line(colour = "black", linewidth = 0.3),
      panel.border = element_rect(colour = "black", fill = NA, linewidth = 0.3),
      panel.grid.major = element_blank(),
      panel.grid.minor = element_blank(), 
      legend.position = "none"
    ),
  "pbmc3k_umap_cell_ontology.pdf", width = 4, height = 4
)

## ===========================================================================
## 3. Explore ontology relationships among pbmc3k annotations
## ===========================================================================
message("3/6 Exploring Cell Ontology relationships...")

cl_ids <- unique(pbmc_terms$cl_id)
hier <- CLhierarchy(ids = cl_ids, clData = cl_data, include_ancestors = TRUE, max_hops = NULL)
save_tab(hier$nodes, "pbmc3k_cl_hierarchy_nodes.csv")
save_tab(hier$edges, "pbmc3k_cl_hierarchy_edges.csv")
save_fig(
  CLhierarchyPlot(cl_ids, cl_data, include_ancestors = TRUE, max_hops = NULL,
                  show_id = TRUE, label_size = 2.5, node_size = 2,
                  query_color = "#D62728", ancestor_color = "#4C78A8"),
  "pbmc3k_cell_ontology_hierarchy.pdf", width = 15, height = 10
)

suppressPackageStartupMessages({
  library(ggraph)
  library(igraph)
})

plot_pbmc_hierarchy <- function(pbmc_terms, cl_data) {
  hierarchy <- CLhierarchy(unique(pbmc_terms$cl_id), cl_data,
                           include_ancestors = TRUE, max_hops = NULL)
  all_nodes <- subset(hierarchy$nodes, grepl("^CL:", id) & !is.na(label))
  all_edges <- subset(hierarchy$edges, from %in% all_nodes$id & to %in% all_nodes$id)
  all_edges <- all_edges[order(all_edges$from, all_edges$to), ]
  full_graph <- igraph::graph_from_data_frame(all_edges, vertices = all_nodes, directed = TRUE)
  query_ids <- all_nodes$id[all_nodes$is_query]
  anchor_ids <- intersect(c("CL:0000000", "CL:0000542", "CL:0000766", "CL:0000842",
                            "CL:0000988", "CL:0000081", "CL:0000225"), all_nodes$id)
  keep_ids <- unique(c(query_ids, anchor_ids))
  ## Preserve actual direct edges along paths to the root and relevant immune or blood cell ancestors.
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
  nodes$node_class <- factor(ifelse(nodes$is_query, "Reviewed PBMC3K terms", "Ontology ancestors"),
                             levels = c("Ontology ancestors", "Reviewed PBMC3K terms"))
  save_tab(nodes, "pbmc3k_cl_hierarchy_display_nodes.csv")
  save_tab(edges, "pbmc3k_cl_hierarchy_display_edges.csv")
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
    scale_fill_manual(values = c("Ontology ancestors" = "#E8EEF5", "Reviewed PBMC3K terms" = "#E9A174")) +
    labs(fill = NULL, title = "PBMC3K Cell Ontology hierarchy") +
    theme_void(base_size = 11) +
    theme(legend.position = "bottom", plot.title = element_text(face = "bold", hjust = 0.5),
           plot.margin = margin(18, 24, 18, 24))
}

p_hierarchy <- plot_pbmc_hierarchy(pbmc_terms, cl_data)
save_fig(p_hierarchy, "pbmc3k_cell_ontology_hierarchy_pub.pdf", width = 10, height = 6.5)

suppressPackageStartupMessages({ library(pheatmap) })
ic <- ontologySimilarity::descendants_IC(cl_data)
sim_lin <- CLsimilarityMatrix(cl_ids, clData = cl_data, method = "lin",
                              information_content = ic, verbose = FALSE)
save_tab(as.data.frame(sim_lin), "pbmc3k_cl_similarity_lin.csv", row.names = TRUE)
p_similarity <- pheatmap(sim_lin, color = colorRampPalette(c("#F7FBFF", "#08306B"))(100),
                         breaks = seq(0, 1, length.out = 101), border_color = "white",
                         treeheight_row = 12, treeheight_col = 12, fontsize = 9,
                         show_colnames = FALSE, silent = TRUE)
save_fig(p_similarity$gtable, "pbmc3k_cl_similarity_heatmap.pdf", width = 8, height = 3.5)

common_ids <- CLcommonAncestor(c("CL:0001054", "CL:0002396"), cl_data, most_specific = TRUE)
save_tab(data.frame(cl_id = common_ids, cl_label = unname(CLid2label(common_ids, cl_data))),
         "pbmc3k_monocyte_common_ancestors.csv")
save_tab(data.frame(id1 = "CL:0001054", id2 = "CL:0002396",
  resnik = CLsimilarity("CL:0001054", "CL:0002396", cl_data, method = "resnik", information_content = ic)),
  "pbmc3k_monocyte_resnik_similarity.csv")
## ===========================================================================
## 4. Roll PBMC annotations to a coarser ontology resolution
## ===========================================================================
message("4/6 Rolling up PBMC annotations...")

## Platelet is the only non-leukocyte singleton in this reviewed PBMC panel.
## Keep it unchanged and resolve the other eight terms into three groups.
platelet_id <- pbmc_terms$cl_id[tolower(pbmc_terms$cl_label) == "platelet"]
rollup_ids <- setdiff(pbmc_terms$cl_id, platelet_id)


cl_ids <- unique(pbmc_terms$cl_id)
stopifnot(identical(unname(platelet_id), "CL:0000233"), length(rollup_ids) == 8L)
retained_ids <- setdiff(cl_ids, rollup_ids)
resolution_suggestion <- CLsuggestResolution(
  rollup_ids, cl_data, target_groups = 3L,
  max_candidate_ancestor_count_values = 6:17, verbose = FALSE
)
resolution_scan <- do.call(rbind, lapply(resolution_suggestion$all_candidates, function(candidate) {
  data.frame(min_group_size = candidate$min_group_size,
    max_candidate_ancestor_count = if (is.null(candidate$max_candidate_ancestor_count)) NA_integer_ else candidate$max_candidate_ancestor_count,
    n_groups = candidate$n_groups, n_rolled = candidate$n_rolled,
    compression_ratio = candidate$compression_ratio, deviation = candidate$deviation,
    error = if (is.null(candidate$error)) NA_character_ else candidate$error)
}))
save_tab(resolution_scan, "pbmc3k_rollup_resolution_scan.csv")

## Parameters refer to distinct input terms and CL ancestor counts, not cells
## or graph distance. The analyst restricts roll-up to eight leukocyte terms,
## then restores the platelet term without changing its identifier.
rollup_min_group_size <- 2L
rollup_max_candidate_ancestor_count <- 8L
inspection_configs <- expand.grid(min_group_size = 1:3, max_candidate_ancestor_count = 6:11,
                                  KEEP.OUT.ATTRS = FALSE)
rollup_inspection <- do.call(rbind, lapply(seq_len(nrow(inspection_configs)), function(i) {
  config <- inspection_configs[i, ]
  output <- CLrollup(rollup_ids, cl_data, min_group_size = config$min_group_size,
                     max_candidate_ancestor_count = config$max_candidate_ancestor_count, verbose = FALSE)$mapping
  output$min_group_size <- config$min_group_size
  output$max_candidate_ancestor_count <- config$max_candidate_ancestor_count
  output
}))
save_tab(rollup_inspection, "pbmc3k_rollup_mapping_inspection.csv")

rollup_result <- CLrollup(rollup_ids, cl_data, min_group_size = rollup_min_group_size,
                         max_candidate_ancestor_count = rollup_max_candidate_ancestor_count, verbose = FALSE)
retained_mapping <- data.frame(original_id = retained_ids,
  original_label = unname(CLid2label(retained_ids, cl_data, strict = TRUE)),
  rolled_id = retained_ids, rolled_label = unname(CLid2label(retained_ids, cl_data, strict = TRUE)), was_rolled = FALSE)
unique_mapping <- rbind(rollup_result$mapping, retained_mapping)
## Expand the unique CL mapping back to all original labels, including the restored platelet term.
rollup_mapping <- unique_mapping[match(pbmc_terms$cl_id, unique_mapping$original_id), ]
rollup_mapping$seurat_label <- pbmc_terms$seurat_label
rollup_mapping$n_cells <- pbmc_terms$n_cells
rollup_mapping <- rollup_mapping[, c("seurat_label", "n_cells", "original_id", "original_label",
                                     "rolled_id", "rolled_label", "was_rolled")]
save_tab(rollup_mapping, "pbmc3k_cell_ontology_rollup.csv")

rollup_id_by_id <- setNames(unique_mapping$rolled_id, unique_mapping$original_id)
rollup_by_id <- setNames(unique_mapping$rolled_label, unique_mapping$original_id)
pbmc_final$cellontools_rollup_id <- unname(rollup_id_by_id[pbmc_final$cellontools_cl_id])
pbmc_final$cellontools_rollup_label <- unname(rollup_by_id[pbmc_final$cellontools_cl_id])
rollup_counts <- as.data.frame(table(pbmc_final$cellontools_rollup_label))
names(rollup_counts) <- c("rolled_label", "n_cells")
save_tab(rollup_counts, "pbmc3k_rollup_counts.csv")
n_rollup_groups <- length(unique(pbmc_final$cellontools_rollup_label))
save_fig(
  DimPlot(pbmc_final, reduction = "umap", group.by = "cellontools_rollup_label",
          label = TRUE, repel = TRUE, label.size = 3.5,
          pt.size = 0.75, shuffle = TRUE, seed = 42, raster = FALSE) +
    ggtitle(sprintf("CellOnTools roll-up (%d groups)", n_rollup_groups)) +
    labs(x = "UMAP 1", y = "UMAP 2") +
    theme_classic(base_size = 11) +
    theme(
      plot.title = element_text(hjust = 0.5, face = "bold"),
      axis.text = element_text(colour = "black"),
      axis.title = element_text(colour = "black"),
      axis.line = element_blank(),
      axis.ticks = element_line(colour = "black", linewidth = 0.3),
      panel.border = element_rect(colour = "black", fill = NA, linewidth = 0.3),
      panel.grid.major = element_blank(),
      panel.grid.minor = element_blank(),
      plot.margin = margin(10, 14, 10, 10),
      legend.position = "none"
    ),
  "pbmc3k_umap_cell_ontology_rollup.pdf", width = 4, height = 4
)


## Reorder the actual terms supplied to CLrollup. Compare the mapping for
## each original ID after restoring the excluded ID in restricted runs.
roll_map <- function(ids, cl, cap = 8L, minimum = 2L) {
  m <- CLrollup(ids, cl, min_group_size = minimum,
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
save_tab(scope_comparison, "pbmc3k_rollup_unrestricted_vs_scoped.csv")
set.seed(42)
stability <- do.call(rbind, lapply(c("scoped", "unrestricted"), function(scope) {
  ids <- if (scope == "scoped") rollup_ids else cl_ids
  orders <- c(list(original = ids, reversed = rev(ids)),
              setNames(replicate(20, sample(ids), simplify = FALSE), paste0("shuffle_", 1:20)))
  reference <- if (scope == "scoped") scoped else unrestricted
  do.call(rbind, lapply(seq_len(nrow(inspection_configs)), function(i) {
    cap <- inspection_configs$max_candidate_ancestor_count[i]
    minimum <- inspection_configs$min_group_size[i]
    baseline <- extend_map(roll_map(ids, cl_data, cap, minimum))
    do.call(rbind, lapply(names(orders), function(test) {
      m <- extend_map(roll_map(orders[[test]], cl_data, cap, minimum))
      data.frame(scope = scope, min_group_size = minimum, cap = cap, test = test,
                 input_order = paste(orders[[test]], collapse = "|"),
                 n_groups = length(unique(m)), changed_vs_original = sum(m != baseline),
                 changed_vs_main_parameters = sum(m != reference),
                 changed_ids_vs_main_parameters = paste(cl_ids[m != reference], collapse = "|"),
                 mapping = paste(paste(names(m), m, sep = "="), collapse = "|"))
    }))
  }))
}))
save_tab(stability, "pbmc3k_rollup_order_stability.csv")
save_tab(subset(stability, test == "original"), "pbmc3k_rollup_parameter_stability.csv")
stopifnot(all(stability$changed_vs_original == 0L))
## ===========================================================================
## 5. Check standardized labels with marker enrichment
## ===========================================================================
message("5/6 Finding pbmc3k markers and running CL enrichment...")

suppressPackageStartupMessages({
  library(clusterProfiler)
  library(enrichplot)
})

marker_db <- CLmarkers("human", check_unique = FALSE, clData = cl_data, unresolved = "error")
save_tab(attr(marker_db, "term_audit"), "pbmc3k_marker_term_audit.csv")
marker_symbols <- unique(marker_db$marker_symbol)
DefaultAssay(pbmc_final) <- "RNA"
Idents(pbmc_final) <- pbmc_final$seurat_annotations
## Derive positive markers for the published groups on normalized RNA.
all_markers <- FindAllMarkers(pbmc_final, assay = "RNA", slot = "data", only.pos = TRUE,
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
save_tab(all_markers, "pbmc3k_all_seurat_markers.csv")
save_tab(top_markers, "pbmc3k_top25_seurat_markers.csv")
gene_clusters <- split(top_markers$gene, top_markers$cluster)
marker_coverage <- do.call(rbind, lapply(seurat_labels, function(label) {
  genes <- gene_clusters[[label]]
  data.frame(seurat_label = label, n_markers = length(genes),
             n_mapped = sum(genes %in% marker_symbols))
}))
save_tab(marker_coverage, "pbmc3k_marker_input_coverage.csv")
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
save_tab(compare_df, "pbmc3k_marker_enrichment_by_annotation.csv")
if (nrow(compare_df) == 0L) stop("CLcompareCluster returned no enriched Cell Ontology terms.")
top_terms <- do.call(rbind, lapply(split(compare_df, compare_df$Cluster), function(x) {
  x <- x[order(x$p.adjust, x$pvalue), ]
  utils::head(x[, c("Cluster", "ID", "Description", "p.adjust")], 3)
}))
save_tab(top_terms, "pbmc3k_top_marker_enriched_cl_terms.csv")

p_enrichment <- enrichplot::dotplot(compare_res, showCategory = 5, font.size = 9) +
  scale_y_discrete(labels = function(x) wrap_label(x, 50)) +
  ggtitle("CellOnTools marker enrichment across PBMC3K annotations") +
  theme(plot.title = element_text(hjust = 0.5), axis.text.x = element_text(angle = 40, hjust = 1))
enrichment_height <- max(10, 3 + 0.3 * length(unique(p_enrichment$data$Description)))
save_fig(p_enrichment, "pbmc3k_marker_enrichment_dotplot.pdf", width = 10, height = enrichment_height)

b_enr <- enrich_one(gene_clusters[["B"]], cl_data)
b_enr_df <- if (is.null(b_enr)) data.frame() else as.data.frame(b_enr)
save_tab(b_enr_df, "pbmc3k_Bcell_marker_enrichment.csv")
if (nrow(b_enr_df)) {
  save_fig(
    enrichplot::dotplot(b_enr, showCategory = 15) +
      scale_y_discrete(labels = function(x) wrap_label(x, 45)) +
      theme_classic(base_size = 11) +
      theme(
        plot.title = element_blank(),
        axis.text = element_text(colour = "black"),
        axis.title = element_text(colour = "black"),
        axis.line = element_blank(),
        axis.ticks = element_line(colour = "black", linewidth = 0.3),
        panel.border = element_rect(colour = "black", fill = NA, linewidth = 0.3),
        panel.grid.major.x = ggplot2::element_blank(),
        panel.grid.major.y = element_line(colour = "grey90", linewidth = 0.5),
        panel.grid.minor = ggplot2::element_blank()
      ),
    "pbmc3k_Bcell_marker_enrichment_dotplot.pdf", width = 6.5, height = 4
  )
}

## ===========================================================================
## 6. Exploratory marker-to-CL concordance summary
## ===========================================================================
message("6/6 Summarizing marker-to-CL concordance...")

## Figure 4B heuristic. CLdepth counts proper CL ancestors; it is not
## graph-hop depth. Specificity across unrelated branches needs cautious interpretation.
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
  selected <- selected[match(pbmc_terms$seurat_label, selected$Cluster), , drop = FALSE]
  selected$seurat_label <- pbmc_terms$seurat_label
  selected$n_cells <- pbmc_terms$n_cells
  selected$standardized_id <- pbmc_terms$cl_id
  selected$standardized_label <- unname(CLid2label(selected$standardized_id, cl))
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
save_tab(ranked, "pbmc3k_representative_term_candidates.csv")
annotation <- summarize_annotation(ranked, "exploratory", cl_data, ic)
primary_annotation <- summarize_annotation(ranked, "pure_significance", cl_data, ic)
save_tab(annotation, "pbmc3k_exploratory_marker_cl_annotation.csv")
save_tab(primary_annotation, "pbmc3k_primary_top_term_concordance.csv")
method_comparison <- data.frame(seurat_label = annotation$seurat_label,
  exploratory_id = annotation$cl_id, pure_significance_id = primary_annotation$cl_id,
  different = annotation$cl_id != primary_annotation$cl_id,
  exploratory_lin = annotation$lin_to_standardized, pure_significance_lin = primary_annotation$lin_to_standardized)
save_tab(method_comparison, "pbmc3k_selection_rule_comparison.csv")
plot_df <- annotation
plot_df$neg_log10_padj <- -log10(pmax(plot_df$p.adjust, .Machine$double.xmin))
## Display the original and reviewed labels together for each group.
## Order the X and Y axes according to matched CL terms.
plot_df$standardized_label <- factor(plot_df$standardized_label,
                                     levels = unique(plot_df$standardized_label))
plot_df$cl_term <- factor(plot_df$cl_term,
                          levels = unique(plot_df$cl_term))

save_fig(
  ggplot(plot_df, aes(x = standardized_label, y = cl_term, size = neg_log10_padj,
                      colour = lin_to_standardized, shape = relationship)) +
    geom_point() +
    scale_size_continuous(range = c(2.8, 7.5)) +
    scale_color_gradient(low = "#327eba", high = "#e06663", limits = c(0, 1)) +
    scale_y_discrete(labels = function(x) wrap_label(x, 45)) +
    labs(x = "Standardized CL terms", y = "Marker-enriched CL terms",
         size = "-log10(adj. P)", colour = "Lin similarity", shape = "CL relationship") +
    theme_classic(base_size = 11) +
    theme(
      plot.title = element_blank(),
      axis.text = element_text(colour = "black"),
      axis.text.x = element_text(angle = 45, hjust = 1),
      axis.title = element_text(colour = "black"),
      axis.line = element_blank(),
      axis.ticks = element_line(colour = "black", linewidth = 0.3),
      panel.border = element_rect(colour = "black", fill = NA, linewidth = 0.3),
      panel.grid.major = element_line(colour = "grey90", linewidth = 0.25),
      panel.grid.minor = element_blank(),
      plot.margin = margin(10, 14, 10, 10)
    ),
  "pbmc3k_marker_cl_annotation_concordance.pdf", width = 8.5, height = 6.5
)


concordance_summary <- rbind(concordance(annotation), concordance(primary_annotation))
save_tab(concordance_summary, "pbmc3k_concordance_summary.csv")

## Detected genes are positive in at least one input cell. For the eligible
## background replicate the group-specific Seurat filters BEFORE the P cutoff.
## FoldChange uses the same normalized data, base and rounded detection rates.
message("6/6 Computing marker-length and background sensitivity...")
rna <- pbmc_final[["RNA"]]
detected <- rownames(rna)[Matrix::rowSums(LayerData(rna, layer = "counts") > 0) > 0]
eligible <- setNames(lapply(seurat_labels, function(label) {
  inside <- colnames(pbmc_final)[as.character(pbmc_final$seurat_annotations) == label]
  fc <- Seurat::FoldChange(rna, cells.1 = inside, cells.2 = setdiff(colnames(pbmc_final), inside),
                           slot = "data", base = 2, pseudocount.use = 1)
  genes <- rownames(fc)[pmax(fc$pct.1, fc$pct.2) >= 0.25 & fc[[1]] >= 0.25]
  stopifnot(all(all_markers$gene[as.character(all_markers$cluster) == label] %in% genes))
  genes
}), seurat_labels)
backgrounds <- list(database = marker_symbols, detected = detected, eligible = eligible, assay = rownames(rna))
saveRDS(backgrounds, file.path(out_dir, "pbmc3k_marker_backgrounds.rds"))
save_tab(do.call(rbind, lapply(names(backgrounds), function(bg) {
  do.call(rbind, lapply(seurat_labels, function(label) {
    genes <- if (bg == "eligible") eligible[[label]] else backgrounds[[bg]]
    data.frame(background = bg, seurat_label = label, n_genes = length(genes),
               n_effective = length(intersect(genes, marker_symbols)))
  }))
})), "pbmc3k_background_coverage.csv")
by_gene <- split(all_markers$gene, all_markers$cluster)
scenario_grid <- rbind(expand.grid(top_n = c(10L, 25L, 50L, 100L),
                                    background = c("database", "detected", "eligible"),
                                    KEEP.OUT.ATTRS = FALSE, stringsAsFactors = FALSE),
                       data.frame(top_n = 25L, background = "assay"))

stopifnot(min(lengths(by_gene)) >= max(scenario_grid$top_n))
save_tab(do.call(rbind, lapply(names(by_gene), function(label) {
  genes <- head(by_gene[[label]], max(scenario_grid$top_n))
  data.frame(seurat_label = label, rank = seq_along(genes), gene = genes,
             mapped = genes %in% marker_symbols, detected = genes %in% detected,
             eligible = genes %in% eligible[[label]])
})), "pbmc3k_sensitivity_marker_inputs.csv")

## Compute the same grid for the target and historical releases with fixed
## source genes and separately recomputed information content. Rank first,
## then join reviewed IDs. Empty groups remain in the denominator.
run_sensitivity <- function(cl, info, main_hits, reference, release, symbols) {
  scenarios <- lapply(seq_len(nrow(scenario_grid)), function(i) {
    bg <- scenario_grid$background[i]
    k <- scenario_grid$top_n[i]
    genes <- lapply(by_gene, head, n = k)
    message("Sensitivity ", release, " ", bg, " top ", k)
    if (bg == "eligible") {
      d <- do.call(rbind, lapply(names(genes), function(label) {
        x <- suppressMessages(enrich_one(genes[[label]], cl, eligible[[label]]))
        if (is.null(x) || !nrow(as.data.frame(x))) return(NULL)
        data.frame(Cluster = label, as.data.frame(x), row.names = NULL)
      }))
    } else if (bg == "database" && k == 25L) {
      d <- main_hits
    } else {
      d <- as.data.frame(suppressMessages(compare_groups(genes, cl,
                                     if (bg == "database") NULL else backgrounds[[bg]])))
    }
    if (is.null(d) || !nrow(d)) stop("No terms for ", release, " / ", bg, " / ", k)
    ranks <- rank_terms(d, cl)
    a <- lapply(methods_used, function(m) summarize_annotation(ranks, m, cl, info))
    details <- do.call(rbind, a)
    details$input_genes <- lengths(genes)[details$seurat_label]
    details$mapped_genes <- vapply(genes, function(g) length(intersect(g, symbols)), integer(1))[details$seurat_label]
    stopifnot(identical(details$method, reference$method),
              identical(details$seurat_label, reference$seurat_label))
    details$reference_id <- reference$cl_id
    details$changed_vs_main <- ifelse(is.na(details$cl_id), !is.na(reference$cl_id),
                                      is.na(reference$cl_id) | details$cl_id != reference$cl_id)
    stats <- do.call(rbind, lapply(a, concordance))
    stats$n_changed_vs_main <- vapply(methods_used, function(m)
      sum(details$changed_vs_main[details$method == m]), integer(1))
    add_keys <- function(x) data.frame(ontology_release = release, top_n = k, background = bg, x)
    list(summary = add_keys(data.frame(n_enriched = nrow(d), stats)),
         detail = add_keys(details), hits = add_keys(ranks))
  })
  lapply(setNames(names(scenarios[[1]]), names(scenarios[[1]])),
         function(key) do.call(rbind, lapply(scenarios, "[[", key)))
}
current_ann <- rbind(annotation, primary_annotation)
scenarios <- run_sensitivity(cl_data, ic, compare_df, current_ann, requested, marker_symbols)
for (part in names(scenarios)) save_tab(scenarios[[part]], paste0("pbmc3k_sensitivity_", part, ".csv"))
save_tab(subset(scenarios$hits, background == "assay"), "pbmc3k_marker_enrichment_assay_universe.csv")
save_tab(subset(scenarios$detail, changed_vs_main), "pbmc3k_changed_representatives.csv")

## Summarize marker-list length and background effects for the two rules.
visual <- subset(scenarios$summary, background != "assay")
visual$rule <- ifelse(visual$method == "exploratory", "Tenfold window and ancestor count", "Minimum adjusted P")
visual$background_name <- factor(visual$background, levels = c("database", "detected", "eligible"),
                               labels = c("Marker database", "Detected RNA genes", "Group-specific eligible genes"))
heat <- rbind(transform(visual, measure = "Exact ID", count = exact_matches),
              transform(visual, measure = "Exact or ancestor-related", count = ancestor_descendant_comparable))
heat$measure <- factor(heat$measure, levels = c("Exact ID", "Exact or ancestor-related"))
save_fig(
  ggplot(heat, aes(factor(top_n, levels = c(10, 25, 50, 100)), background_name, fill = count)) +
    geom_tile(colour = "white", linewidth = 1) +
    geom_text(aes(label = paste0(count, "/9"), colour = count >= 6), size = 4.2) +
    scale_colour_manual(values = c("FALSE" = "#102E3F", "TRUE" = "white"), guide = "none") +
    scale_fill_gradient(low = "#F0F6F7", high = "#115778", limits = c(0, 9), guide = "none") +
    scale_y_discrete(limits = rev(levels(visual$background_name))) +
    facet_grid(measure ~ rule) +
    labs(title = "PBMC3K marker concordance across analysis settings", 
         x = "Markers per annotation group",
         y = NULL) +
    theme_minimal(base_size = 11) +
    theme(panel.grid = element_blank(), strip.text = element_text(face = "bold"),
          plot.title = element_text(face = "bold"), strip.text.y = element_text(angle = 0),
          plot.margin = margin(14, 18, 14, 14)),
  "pbmc3k_marker_sensitivity.pdf", width = 11.5, height = 5.3)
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

old_symbols <- unique(CLmarkers("human", clData = old_cl, unresolved = "error")$marker_symbol)
previous <- run_sensitivity(old_cl, old_ic, old_hits, old_ann, old_date, old_symbols)
for (part in names(previous)) write_version(previous[[part]], paste0("historical_sensitivity_", part, ".csv"))
sensitivity_delta <- merge(previous$detail, scenarios$detail, by = c("method", "top_n", "background", "seurat_label"),
                          suffixes = c("_historical", "_current"), all = TRUE)
write_version(sensitivity_delta[, c("method", "top_n", "background", "seurat_label", "cl_id_historical",
             "cl_id_current", "lin_to_standardized_historical", "lin_to_standardized_current")],
             "sensitivity_selection.csv")
write_version(rbind(previous$summary, scenarios$summary), "sensitivity_summary_both_releases.csv")

run_summary <- data.frame(
  metric = c("raw_cells", "qc_pass", "cells", "RNA_genes", "original_labels", "unique_CL_IDs",
             "rollup_groups", "hierarchy_nodes", "hierarchy_edges", "all_marker_rows", "top_marker_rows",
             "enrichment_rows", "B_cell_enrichment_rows", "detected_genes", "effective_detected_genes"),
  value = c(nrow(qc_cells), sum(pass), ncol(pbmc_final), nrow(rna), nrow(pbmc_terms), length(cl_ids),
            n_rollup_groups, nrow(hier$nodes), nrow(hier$edges), nrow(all_markers), nrow(top_markers),
            nrow(compare_df), nrow(b_enr_df), length(detected), length(intersect(detected, marker_symbols))))
save_tab(run_summary, "pbmc3k_run_summary.csv")

run_parameters <- list(
  seed = 42L, input = "SeuratData::LoadData, pbmc3k for QC and pbmc3k.final for downstream analysis",
  filtering = "tutorial QC on raw: 200 < nFeature_RNA < 2500 and percent.mt < 5",
  embedding = "unchanged tutorial UMAP", preserved_separately = "Platelet",
  marker_assay = "RNA", marker_slot = "data", marker_group_by = "seurat_annotations", marker_test = "wilcox",
  only_pos = TRUE, min_pct = 0.25, logfc_threshold = 0.25, top_markers_per_group = 25L,
  marker_order = "p_val_adj ascending, fold change descending (Seurat output order for residual ties)",
  enrichment_universe = "all genes in bundled human marker database (universe = NULL)",
  pvalue_cutoff = 0.05, qvalue_cutoff = 0.2, p_adjust_method = "BH",
  rollup_labels = setdiff(seurat_labels, "Platelet"), rollup_min_group_size = rollup_min_group_size,
  rollup_max_candidate_ancestor_count = rollup_max_candidate_ancestor_count,

  ranking_rules = c("ascending adjusted P, raw P, source row",
                    "within 10x minimum adjusted P then decreasing ancestor count, increasing adjusted P, raw P, source row"),
  zero_minimum = "Only exact zeros enter the tenfold window",
  marker_return_threshold = 0.01, sensitivity = scenario_grid,
  detected = "positive RNA counts in at least one cell",
  eligible = "per group: max(pct.1, pct.2) >= 0.25 and positive log2FC >= 0.25 before P filtering",
  review = "Fixed dictionary, OLS candidates retained as separate evidence",
  rollup_grid = inspection_configs,
  rollup_order_tests = "original, reversed, 20 permutations x 6 caps x 3 minimum sizes x 2 scopes"
)
run_provenance <- data.frame(
  analysis_started_utc = started_utc,
  results_computed_utc = format(Sys.time(), tz = "UTC", usetz = TRUE),
  R_version = R.version.string, CellOnTools_version = cl_version$package_version,
  release_source_commit = "0201432081c3328b2aac2716e9b5e5210c816c4f",
  build_type = "CellOnTools 0.2.1 release source",
  release_tar_sha256 = Sys.getenv("CELLONTOOLS_PATCH_SHA256"),
  Seurat_version = as.character(packageVersion("Seurat")),
  SeuratData_version = as.character(packageVersion("SeuratData")),
  pbmc3k_version = as.character(packageVersion("pbmc3k.SeuratData")),
  ontology_release = cl_version$ontology_release, ontology_source = cl_version$ontology_source,
  ontology_md5 = cl_version$ontology_md5, ontology_sha256 = cl_version$ontology_sha256,
  marker_release = cl_version$marker_release,
  ols_release = if (has_review) paste(unique(snapshot$ols_release), collapse = "|") else NA_character_,
  candidate_md5 = if (has_review) unname(tools::md5sum(review_path)) else NA_character_,
  script_md5 = unname(tools::md5sum(file.path(script_dir, "pbmc3k_cellontools_case_study.R"))),
  marker_universe = "bundled marker database (universe = NULL)"
)
save_tab(run_provenance, "run_provenance.csv")
dput(run_parameters, file = file.path(out_dir, "run_parameters.R"))
capture.output(sessionInfo(), file = file.path(out_dir, "sessionInfo.txt"))
pbmc_final@misc$cellontools_case_study <- list(parameters = run_parameters,
  provenance = run_provenance)

## Explicitly save the same object used for all current annotation plots/tables.
saveRDS(pbmc_final, file.path(out_dir, "pbmc3k_cellontools_annotated.rds"), compress = "gzip")
print(run_summary)
print(rollup_counts)
print(concordance_summary)
message("Completed. Results saved to: ", normalizePath(out_dir, winslash = "/"))
