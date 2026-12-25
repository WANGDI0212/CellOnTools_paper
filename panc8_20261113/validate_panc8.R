## Independent checks for the archived manuscript scenario. Run after the main script.
options(stringsAsFactors = FALSE)
suppressPackageStartupMessages({
  library(Seurat)
  library(SeuratData)
  library(CellOnTools)
})
file_arg <- grep("^--file=", commandArgs(FALSE), value = TRUE)
base <- if (length(file_arg)) dirname(normalizePath(sub("^--file=", "", file_arg[1]))) else getwd()
out <- file.path(base, "panc8_results")
vdir <- file.path(out, "validation")
dir.create(vdir, showWarnings = FALSE)
tab <- function(n) read.csv(file.path(out, "tables", paste0("panc8_", n, ".csv")),
                            check.names = FALSE, fileEncoding = "UTF-8")
readout <- function(...) read.csv(file.path(out, ...), check.names = FALSE, fileEncoding = "UTF-8")
savev <- function(x, name) write.csv(x, file.path(vdir, name), row.names = FALSE)
checks <- data.frame(test = character(), passed = logical())
check <- function(name, ...) {
  ok <- isTRUE(all(unlist(list(...))))
  checks <<- rbind(checks, data.frame(test = name, passed = ok))
  savev(checks, "checks.csv")
  message(if (ok) "PASS " else "FAIL ", name)
  if (!ok) stop(name)
}
close_num <- function(a, b, tol = 1e-9) {
  length(a) == length(b) && identical(as.vector(is.na(a)), as.vector(is.na(b))) &&
    all(abs(a - b) <= tol * pmax(abs(a), abs(b), 1e-290), na.rm = TRUE)
}
md5 <- function(path) unname(tools::md5sum(path))
prov <- readout("tables", "run_provenance.csv")
parms <- dget(file.path(out, "run_parameters.R"))
cl <- CLload(local_obo = file.path(out, "cl.obo"), release = "2026-11-13",
             prefer_local = TRUE, verbose = FALSE)
ver <- CLversion(cl, online = FALSE)
## The archived analysis and a later figure replay may use different scripts.
## Verify BOTH sources and all PDFs without rewriting the original run record.
source_name <- "panc8_cellontools_case_study.R"
plot_md5 <- md5(file.path(base, source_name))
analysis_md5 <- plot_md5
if (!identical(prov$script_md5, plot_md5)) {
  archive <- file.path(base, "panc8_before_plot_update.zip")
  stopifnot(file.exists(archive))
  old_source <- utils::unzip(archive, files = source_name, exdir = tempdir())
  stopifnot(length(old_source) == 1L, file.exists(old_source))
  analysis_md5 <- md5(old_source)
  record <- readout("validation", "figure_sources.csv")
  actual <- list.files(file.path(out, "figures"), "[.]pdf$")
  check("Figure replay source and rendered PDF hashes",
        nrow(record) == 14L, !anyDuplicated(record$name), setequal(record$name, actual),
        all(c("plot_script_md5", "analysis_script_md5", "figure_md5") %in% names(record)),
        record$plot_script_md5 == plot_md5, record$analysis_script_md5 == analysis_md5,
        record$figure_md5 == md5(file.path(out, "figures", record$name)))
}
check("Package, target CL snapshot and hash integrity",
      ver$package_version == "0.2.1", ver$package_version == prov$CellOnTools_version,
      ver$ontology_release == "2026-11-13", ver$marker_release == "2026-06-08",
      prov$ontology_sha256 == ver$ontology_sha256, prov$ontology_md5 == ver$ontology_md5,
      prov$script_md5 == analysis_md5,
      parms$seed == 42L, parms$integration_reference == "indrop")
## Optional source verification for a checkout beside the case study.
pkg <- file.path(base, "..", "CellOnTools")
if (file.exists(file.path(pkg, "DESCRIPTION")) && nzchar(Sys.which("git"))) {
  git <- function(...) system2("git", c("-C", shQuote(pkg), ...), stdout = TRUE)
  if (identical(git("rev-parse", "HEAD"), prov$release_source_commit)) {
    ns <- asNamespace("CellOnTools")
    src <- new.env(parent = ns)
    for (f in list.files(file.path(pkg, "R"), "[.]R$", full.names = TRUE))
      sys.source(f, envir = src, keep.source = FALSE)
    fn <- Filter(function(n) is.function(src[[n]]), ls(src, all.names = TRUE))
    match_source <- vapply(fn, function(n) identical(body(src[[n]]), body(ns[[n]])) &&
      identical(formals(src[[n]]), formals(ns[[n]])), logical(1))
    savev(data.frame(commit = prov$release_source_commit, name = fn, same_code = match_source),
          "package_functions.csv")
    check("Installed functions and release R source", length(fn) > 0, all(match_source),
          length(git("diff", "--name-only", "HEAD", "--", "R", "DESCRIPTION")) == 0)
  }
}
x <- readRDS(file.path(out, "panc8_cellontools_annotated.rds"))
raw <- LoadData("panc8")
original <- raw[[]]
cells <- colnames(raw)
obj <- x[[]][cells, , drop = FALSE]
check("Valid object, all cells, RNA genes, platforms and replicate labels",
      isTRUE(validObject(x)), ncol(x) == 14890L, !anyDuplicated(colnames(x)),
      setequal(cells, colnames(x)), setequal(rownames(raw[["RNA"]]), rownames(x[["RNA"]])),
      length(unique(obj$tech)) == 5L, length(unique(obj$replicate)) == 8L,
      length(unique(obj$celltype)) == 13L, DefaultAssay(x) == "RNA")
check("Original metadata, including factor levels and grouping",
      vapply(names(original), function(n) identical(original[[n]], obj[[n]]), logical(1)),
      all(as.character(Idents(x)) == as.character(x$celltype)))
cnt <- LayerData(raw, assay = "RNA", layer = "counts")
newcnt <- LayerData(x, assay = "RNA", layer = "counts")[rownames(cnt), cells]
check("Exact RNA count matrix after matching cells and genes",
      identical(dimnames(cnt), dimnames(newcnt)), Matrix::nnzero(cnt - newcnt) == 0L)
check("Mitochondrial percentages and platform-specific QC",
      isTRUE(all.equal(unname(obj$percent.mt), unname(PercentageFeatureSet(raw, pattern = "^MT-")),
                       check.attributes = FALSE)),
      nrow(tab("qc_by_technology")) == 15, all(tab("qc_by_technology")$removed == 0))
coords <- tab("umap_coordinates")
check("Both UMAP coordinate exports and PCA",
      identical(coords$cell, cells), ncol(coords) == 5,
      all(is.finite(Embeddings(x, "pca"))), ncol(Embeddings(x, "pca")) == 30L,
      close_num(as.matrix(coords[, 2:3]), Embeddings(x, "umap.unintegrated")[cells, ]),
      close_num(as.matrix(coords[, 4:5]), Embeddings(x, "umap")[cells, ]),
      all(is.finite(as.matrix(coords[, -1]))))
check("Provenance embedded in final RDS", identical(x@misc$cellontools_case_study$parameters, parms),
      x@misc$cellontools_case_study$provenance$script_md5 == prov$script_md5)
bg <- readRDS(file.path(out, "panc8_marker_backgrounds.rds"))
check("Detected and complete RNA backgrounds",
      setequal(bg$detected, rownames(cnt)[Matrix::rowSums(cnt > 0) > 0]),
      setequal(bg$assay, rownames(cnt)))
rm(raw, cnt, newcnt)
invisible(gc())
dict <- tab("reviewed_cl_dictionary")
dec <- tab("mapping_decisions")
ids <- unique(dict$cl_id)
labels <- as.character(obj$celltype)
idx <- match(labels, dict$seurat_label)
check("Thirteen source labels, twelve active IDs and exact per-cell dictionary",
      nrow(dict) == 13L, !anyDuplicated(dict$seurat_label), length(ids) == 12L,
      all(ids %in% cl$id), !any(cl$obsolete[ids] %in% TRUE),
      all(dict$cl_label == cl$name[dict$cl_id]), all(obj$cellontools_cl_id == dict$cl_id[idx]),
      all(obj$cellontools_cl_label == dict$cl_label[idx]),
      all(obj$cellontools_cl_depth == dict$cl_depth[idx]),
      all(dict$n_cells == table(labels)[dict$seurat_label]), all(dict$n_ancestors == dict$cl_depth))
check("Exact lookup and explicit state handling",
      sum(dict$exact_match) == 1, dict$seurat_label[dict$exact_match] == "macrophage",
      nrow(tab("unresolved_mappings")) == 0, sum(dict$state_preserved) == 2,
      all(dict$cl_id[dict$state_preserved] == "CL:0002410"),
      dict$cl_id[dict$seurat_label == "gamma"] == "CL:0002275",
      all(ids %in% tab("cl_definition_evidence")$cl_id))
path <- file.path(out, "review", "panc8_ols_mapping_candidates.rds")
cand <- readRDS(path)
audit <- readout("review", "panc8_ols_candidate_audit.csv")
online <- readout("review", "panc8_ols_version.csv")
## The latest published CL may postdate the pinned snapshot available in OLS.
check("Pinned CL target, OLS release, query coverage, audit and acinar context",
      prov$candidate_md5 == md5(path), online$target_release == ver$ontology_release,
      as.Date(online$latest_release) >= as.Date(online$target_release),
      online$ols_release == ver$ontology_release, online$target_sha256 == ver$ontology_sha256,
      all(cand$ontology_release == ver$ontology_release), all(cand$ols_release == ver$ontology_release),
      all(audit$ontology_release == ver$ontology_release), all(audit$ols_release == ver$ontology_release),
      setequal(cand$query_original, c(dict$seurat_label, dict$query_label)),
      all(cand$mapping_source == "ols"), all(cand$match_status == "matched"),
      all(cand$cl_id %in% cl$id), all(cand$cl_label == cl$name[cand$cl_id]),
      nrow(audit) == nrow(attr(cand, "candidate_audit")),
      identical(audit$original_id, attr(cand, "candidate_audit")$original_id),
      dec$original_rank[dec$seurat_label == "acinar"] == 3L)
nodes <- tab("cl_hierarchy_nodes")
edges <- tab("cl_hierarchy_edges")
display <- tab("cl_hierarchy_display_edges")
edgekeys <- function(d) paste(d$from, d$to)
check("Hierarchy with direct parent edges and valid figure subset",
      nrow(nodes) == 69L, nrow(edges) == 109L, setequal(nodes$id[nodes$is_query], ids),
      all(edgekeys(display) %in% edgekeys(edges)),
      mapply(function(x, y) y %in% cl$parents[[x]], edges$from, edges$to),
      all(ids %in% tab("cl_hierarchy_display_nodes")$id))
lin <- as.matrix(tab("cl_similarity_lin")[, -1])
info <- ontologySimilarity::descendants_IC(cl)
simg <- function(a, b) if (is.na(a)) NA_real_ else CLsimilarity(a, b, cl, method = "lin", information_content = info)
independent <- outer(ids, ids, Vectorize(simg))
check("All 144 Lin entries, symmetry, bounds, diagonal and alpha/beta common ancestor",
      close_num(lin, independent), all(abs(lin - t(lin)) < 1e-10),
      all(abs(diag(lin) - 1) < 1e-10), all(lin >= 0 & lin <= 1 + 1e-12),
      "CL:0008024" %in% tab("alpha_beta_common_ancestors")$cl_id,
      close_num(tab("alpha_beta_resnik_similarity")$resnik,
                CLsimilarity("CL:0000171", "CL:0000169", cl, method = "resnik", information_content = info)))
roll <- tab("cell_ontology_rollup")
expected <- setNames(dict$cl_id, dict$seurat_label)
expected[c("alpha", "beta", "gamma", "epsilon", "delta")] <- "CL:0008024"
expected[c("acinar", "ductal")] <- "CL:1001433"
check("Reviewed 7-to-2 epithelial scope, 5 unchanged identities and 14,890 cells",
      all(obj$cellontools_rollup_id == expected[labels]), all(roll$rolled_id == expected[roll$seurat_label]),
      all(obj$cellontools_rollup_label == cl$name[obj$cellontools_rollup_id]),
      nrow(tab("rollup_counts")) == 7, sum(tab("rollup_counts")$n_cells) == length(cells))
ord <- tab("rollup_order_stability")
params <- tab("rollup_parameter_stability")
check("All order tests compare aligned ID mappings at both scopes and five caps",
      nrow(ord) == 220L, nrow(params) == 10L, all(table(ord$scope, ord$cap) == 22L),
      all(ord$changed_vs_original == 0L),
      all(vapply(split(ord$mapping, list(ord$scope, ord$cap)), function(z) length(unique(z)) == 1L, logical(1))))

## Match the inputs of every differential-expression test to the archived gene lists.
markers <- tab("all_seurat_markers")
top <- tab("top25_seurat_markers")
genes <- split(as.character(markers$gene), markers$cluster)
check("All positive Seurat results and the top 25 genes per group",
      nrow(markers) == 19823L, nrow(top) == 325L, length(genes) == 13L, all(table(top$cluster) == 25L),
      all(markers$p_val < 0.01), all(markers$avg_log2FC >= 0.25),
      all(pmax(markers$pct.1, markers$pct.2) >= 0.25),
      vapply(names(genes), function(label) {
        z <- markers[markers$cluster == label, ]
        identical(z$gene[order(z$p_val_adj, -z$avg_log2FC)][1:25], top$gene[top$cluster == label])
      }, logical(1)))
## Second calculation of the eligible background directly from the RNA layer.
norm <- LayerData(x, assay = "RNA", layer = "data")
group_index <- match(as.character(x$celltype), names(genes))
design <- Matrix::sparseMatrix(i = seq_along(group_index), j = group_index, x = 1)
sizes <- as.integer(Matrix::colSums(design))
positive <- as.matrix((norm > 0) %*% design)
total <- as.matrix(expm1(norm) %*% design)
qc <- do.call(rbind, lapply(names(genes), function(label) {
  i <- match(label, names(genes))
  n <- sizes[i]
  rest <- sum(sizes) - n
  p1 <- round(positive[, i] / n, 3)
  p2 <- round((rowSums(positive) - positive[, i]) / rest, 3)
  lfc <- log2((total[, i] + 1) / n) - log2((rowSums(total) - total[, i] + 1) / rest)
  eligible <- rownames(norm)[pmax(p1, p2) >= 0.25 & lfc >= 0.25]
  data.frame(label = label, n_eligible = length(eligible),
             same_background = setequal(eligible, bg$eligible[[label]]),
             all_positive_markers_eligible = all(genes[[label]] %in% eligible),
             max_log2fc_error = max(abs(lfc[genes[[label]]] - markers$avg_log2FC[markers$cluster == label])))
}))
savev(qc, "de_filter_checks.csv")
check("Independent RNA eligibility and log2 fold changes", qc$same_background,
      qc$all_positive_markers_eligible, qc$max_log2fc_error < 1e-8)
rm(x, norm, positive, total)
invisible(gc())
db <- CLmarkers("human", clData = cl, unresolved = "error")
term <- unique(db[, c("CL_ID", "marker_symbol")])
term <- term[!is.na(term$marker_symbol) & nzchar(term$marker_symbol), ]
symbols <- unique(term$marker_symbol)
term_genes <- split(term$marker_symbol, term$CL_ID)
coverage <- tab("background_coverage")
audit_terms <- tab("marker_term_audit")
get_bg <- function(kind, label) if (kind == "eligible") bg$eligible[[label]] else bg[[kind]]
check("Annotation snapshot, active terms, background intersections and denominators",
      length(symbols) == 15474L, setequal(symbols, bg$database),
      sum(audit_terms$n_rows) == nrow(db), all(term$CL_ID %in% cl$id), nrow(coverage) == 52L,
      mapply(function(kind, label, n, effective) {
        b <- get_bg(kind, label)
        n == length(b) && effective == length(intersect(b, symbols))
      }, coverage$background, coverage$seurat_label, coverage$n_genes, coverage$n_effective))
enrichment <- tab("marker_enrichment_by_annotation")
beta <- tab("beta_marker_enrichment")
compare_beta <- enrichment[enrichment$Cluster == "beta", ]
check("All enrichment rows, beta single-group replication and top beta identity",
      nrow(enrichment) == 527L, nrow(beta) == 20L, beta$ID[1] == "CL:0000169",
      setequal(beta$ID, compare_beta$ID),
      close_num(beta$p.adjust, compare_beta$p.adjust[match(beta$ID, compare_beta$ID)]))
hits <- tab("sensitivity_hits")
results <- tab("sensitivity_detail")
summary_ <- tab("sensitivity_summary")
check("Thirteen background/length settings, two rules, 13 retained groups",
      nrow(summary_) == 26L, nrow(results) == 338L,
      !anyDuplicated(results[, c("background", "top_n", "method", "seurat_label")]),
      all(summary_$n_groups == 13L))
## Rebuild intersecting terms from unique CL ID / gene pairs. Recompute
## hypergeometric tails and BH adjustment on every tested term before filtering.
stats_checks <- do.call(rbind, lapply(seq_len(nrow(parms$sensitivity)), function(i) {
  k <- parms$sensitivity$top_n[i]
  kind <- parms$sensitivity$background[i]
  d <- hits[hits$background == kind & hits$top_n == k, ]
  do.call(rbind, lapply(names(genes), function(label) {
    s <- d[d$Cluster == label, ]
    u <- intersect(symbols, get_bg(kind, label))
    g <- intersect(head(genes[[label]], k), u)
    overlap <- table(term$CL_ID[term$marker_symbol %in% g])
    M <- vapply(term_genes[names(overlap)], function(v) sum(v %in% u), integer(1))
    ok <- M >= 1L & M <= 10000L
    M <- M[ok]
    observed <- as.numeric(overlap)[ok]
    raw_p <- phyper(observed - 1, M, length(u) - M, length(g), lower.tail = FALSE)
    adj <- p.adjust(raw_p, method = "BH")
    qv <- tryCatch(qvalue::qvalue(raw_p, lambda = 0.05, pi0.method = "bootstrap")$qvalues,
                   error = function(e) rep(NA_real_, length(raw_p)))
    keep <- raw_p <= 0.05 & adj <= 0.05
    if (!anyNA(qv[keep])) keep <- keep & qv <= 0.2
    m <- match(s$ID, names(M))
    data.frame(background = kind, top_n = k, label = label, tested = length(M),
      reported = nrow(s), database_overlap = length(u), genes_tested = length(g),
      same_hits = setequal(s$ID, names(M)[keep]) && !anyDuplicated(s$ID),
      same_counts = all(s$Count == observed[m]) &&
        all(s$BgRatio == paste0(M[m], "/", length(u))) &&
        all(s$GeneRatio == paste0(observed[m], "/", length(g))),
      same_p = close_num(s$pvalue, raw_p[m]), same_adjustment = close_num(s$p.adjust, adj[m]))
  }))
}))
savev(stats_checks, "enrichment_recalculation.csv")
check("Independent hypergeometric probabilities, BH, filtering and reported counts for 169 comparisons",
      nrow(stats_checks) == 169L, stats_checks$same_hits, stats_checks$same_counts,
      stats_checks$same_p, stats_checks$same_adjustment)
rank_ok <- vapply(seq_len(nrow(results)), function(i) {
  y <- results[i, ]
  z <- hits[hits$background == y$background & hits$top_n == y$top_n &
              hits$Cluster == y$seurat_label, ]
  if (!nrow(z)) return(is.na(y$cl_id) && y$relationship == "no_enrichment")
  if (y$method == "exploratory") {
    z <- z[z$p.adjust <= min(z$p.adjust) * 10, ]
    z <- z[order(-CLdepth(z$ID, cl), z$p.adjust, z$pvalue, z$source_row), ]
  } else z <- z[order(z$p.adjust, z$pvalue, z$source_row), ]
  a <- z$ID[1]
  b <- dict$cl_id[match(y$seurat_label, dict$seurat_label)]
  rel <- if (a == b) "exact" else if (a %in% CLancestors(b, cl)[[1]]) "ancestor" else
    if (b %in% CLancestors(a, cl)[[1]]) "descendant" else "other"
  isTRUE(y$cl_id == a && y$standardized_id == b && y$relationship == rel &&
           close_num(y$lin_to_standardized, simg(a, b)))
}, logical(1))
check("Independent representative ranking, relationship and Lin for 338 rows", rank_ok)
check("Every sensitivity summary", vapply(seq_len(nrow(summary_)), function(i) {
  z <- summary_[i, ]
  y <- results[results$background == z$background & results$top_n == z$top_n & results$method == z$method, ]
  z$n_enriched == sum(hits$background == z$background & hits$top_n == z$top_n) &&
    sum(y$same_lineage) == z$ancestor_descendant_comparable && sum(y$relationship == "exact") == z$exact_matches &&
    sum(!is.na(y$cl_id)) == z$n_with_enrichment &&
    close_num(z$median_lin, median(y$lin_to_standardized, na.rm = TRUE)) &&
    sum(y$changed_vs_main) == z$n_changed_vs_main
}, logical(1)))
main <- tab("concordance_summary")
check("Main concordance, both rules",
      nrow(main) == 2L, all(main$exact_matches == 9), all(main$ancestor_descendant_comparable == 12),
      all(main$median_lin == 1), !any(tab("selection_rule_comparison")$different))
vs <- function(n) readout("version_comparison", paste0(n, ".csv"))
delta <- vs("comparison_summary")
pairs <- vs("lin_pairs")
joined <- vs("enrichment")
check("Historical versus current versions with shared inputs",
      nrow(pairs) == 66L, delta$changed_lin_pairs == sum(abs(pairs$delta) > 1e-12),
      close_num(delta$max_abs_lin_change, max(abs(pairs$delta))), nrow(joined) == 527L,
      delta$added == 0, delta$removed == 0, delta$renamed_rows == 2,
      all(joined$p.adjust_current == joined$p.adjust_historical),
      all(vs("rollup")$historical == vs("rollup")$current),
      all(vs("selection")$historical == vs("selection")$current))
## Consistency across the stand-alone exports and the relevant sensitivity rows.
row_key <- function(d) paste(d$Cluster, d$ID)
same_table <- function(a, b) {
  j <- match(row_key(a), row_key(b))
  nrow(a) == nrow(b) && !anyNA(j) && !anyDuplicated(row_key(b)) &&
    all(a$Count == b$Count[j]) && close_num(a$p.adjust, b$p.adjust[j])
}
check("Default and assay enrichment exports agree with sensitivity tables",
      same_table(enrichment, subset(hits, background == "database" & top_n == 25L)),
      same_table(tab("marker_enrichment_assay_universe"), subset(hits, background == "assay")),
      same_table(tab("representative_term_candidates"), enrichment))
## Verify the two query sets and reconstruct ranks from the actual candidate IDs.
prefix_labels <- c("acinar", "alpha", "beta", "delta", "gamma")
expected_queries <- ifelse(dec$seurat_label %in% prefix_labels,
                           paste("pancreatic", dec$seurat_label), dec$seurat_label)
lookup_rank <- function(queries) {
  keys <- paste(cand$query_original, cand$cl_id)
  cand$rank[match(paste(queries, dec$cl_id), keys)]
}
check("Only five original labels receive a pancreatic prefix",
      identical(dec$seurat_label, dict$seurat_label), identical(dec$cl_id, dict$cl_id),
      identical(dec$query_label, expected_queries), identical(dict$query_label, expected_queries),
      identical(parms$query_prefix_labels, prefix_labels), parms$query_prefix == "pancreatic",
      online$n_queries == 18L, length(unique(cand$query_original)) == 18L,
      online$max_results == 10L, online$package_version == prov$CellOnTools_version)
ranks <- tab("mapping_summary")
check("Retrieval counts match archived ranks for original and tissue-informed queries",
      ranks$prefixed_labels == sum(dec$query_label != dec$seurat_label),
      identical(dec$original_rank, lookup_rank(dec$seurat_label)),
      identical(dec$expanded_rank, lookup_rank(dec$query_label)),
      all(c(ranks$original_top1, ranks$original_top2, ranks$original_top10) ==
          vapply(c(1L, 2L, 10L), function(k) sum(dec$original_rank <= k, na.rm = TRUE), integer(1))),
      all(c(ranks$expanded_top1, ranks$expanded_top2, ranks$expanded_top10) ==
          vapply(c(1L, 2L, 10L), function(k) sum(dec$expanded_rank <= k, na.rm = TRUE), integer(1))))
check("Reviewed terms in the top two with endothelial and schwann ranked second",
      all(dec$expanded_rank == ifelse(dec$seurat_label %in% c("endothelial", "schwann"), 2L, 1L)),
      all(dec$original_candidate_count == table(cand$query_original)[dec$seurat_label]),
      setequal(dec$seurat_label[is.na(dec$original_rank)], c("alpha", "beta", "delta", "gamma")),
      all(table(cand$query_original) <= 10))
check("Run summary and sample cross-tabulations",
      identical(tab("run_summary")$value,
          c(14890L, 34363L, 5L, 8L, 13L, 12L, 7L, 69L, 109L, 19823L, 325L, 527L)),
      sum(tab("annotation_by_technology")$Freq) == 14890L,
      sum(tab("annotation_by_replicate")$Freq) == 14890L,
      sum(tab("marker_input_coverage")$n_mapped) == 312L)
## Optional reference comparison to the previous downstream-only validation.
reference <- file.path(base, "..", "CellOnTools_0.2.0_validation")
if (file.exists(file.path(reference, "panc8-input.rds"))) {
  prior <- readRDS(file.path(reference, "panc8-input.rds"))
  ref <- read.csv(file.path(reference, "panc8-2026-11-13-enrichment.csv"))
  matched <- match(paste(enrichment$Cluster, enrichment$ID), paste(ref$Cluster, ref$ID))
  check("Previous downstream validation versus new end-to-end results",
        all(vapply(names(genes), function(n) identical(as.character(prior$g[[n]]), head(genes[[n]], 25)), logical(1))),
        !anyNA(matched), length(matched) == nrow(ref), close_num(enrichment$p.adjust, ref$p.adjust[matched]))
}
pdfs <- list.files(file.path(out, "figures"), "[.]pdf$", full.names = TRUE)
pdfcheck <- do.call(rbind, lapply(pdfs, function(f) {
  txt <- pdftools::pdf_text(f)
  bitmap <- pdftools::pdf_render_page(f, page = 1, dpi = 36, numeric = TRUE)
  data.frame(name = basename(f), pages = length(txt), chars = sum(nchar(txt)),
             fonts_embedded = all(pdftools::pdf_fonts(f)$embedded),
             width = dim(bitmap)[2], height = dim(bitmap)[1], ink = mean(bitmap[, , 1:3] < 0.98))
}))
savev(pdfcheck, "figure_checks.csv")
check("All 14 one-page PDF figures render with text and non-blank pixels",
      nrow(pdfcheck) == 14L, pdfcheck$pages == 1L, pdfcheck$chars > 20, pdfcheck$ink > 0.001)
check("Embedded fonts and correct labels for both pre-integration plots",
      all(pdfcheck$fonts_embedded),
      grepl("Seurat annotations", pdftools::pdf_text(file.path(out, "figures", "panc8_umap_unintegrated_annotations.pdf"))),
      grepl("technology", pdftools::pdf_text(file.path(out, "figures", "panc8_umap_unintegrated_technology.pdf"))))
## Compare the PDF grid in reading order with the original sensitivity results.
heat_pdf <- file.path(out, "figures", "panc8_marker_sensitivity.pdf")
tiles <- pdftools::pdf_data(heat_pdf)[[1]]
tiles <- tiles[grepl("^[0-9]+/13$", tiles$text), ]
visual <- subset(summary_, background != "assay")
visual <- visual[order(match(visual$background, c("database", "detected", "eligible")),
                       match(visual$method, c("pure_significance", "exploratory")),
                       visual$top_n), ]
expected <- paste0(c(visual$exact_matches, visual$ancestor_descendant_comparable), "/13")
check("Marker sensitivity heatmap matches all 48 archived counts in position",
      nrow(tiles) == 48L, length(unique(tiles$y)) == 6L, all(table(tiles$y) == 8L),
      identical(tiles$text[order(tiles$y, tiles$x)], expected))
baseline_file <- file.path(vdir, "first_run_hashes.csv")
if (file.exists(baseline_file)) {
  first <- read.csv(baseline_file)
  first$current_md5 <- unname(tools::md5sum(file.path(out, first$file)))
  first$same <- first$current_md5 == first$md5
  savev(first, "replication.csv")
  message("Compared with first run: ", sum(first$same), " / ", nrow(first), " byte-identical CSV files.")
  if (identical(Sys.getenv("PANC8_CHECK_REPLICATE"), "1"))
    check("Repeated computation on this machine", nrow(first) == 51L, all(first$same))
}
files <- list.files(base, recursive = TRUE, full.names = TRUE)
files <- files[!grepl("/validation/|[.]log$|[.]Rproj[.]user/", files)]
savev(data.frame(path = substring(files, nchar(base) + 2L), bytes = file.size(files),
                 md5 = unname(tools::md5sum(files))), "manifest.csv")
message("ALL CHECKS PASSED: ", nrow(checks))
