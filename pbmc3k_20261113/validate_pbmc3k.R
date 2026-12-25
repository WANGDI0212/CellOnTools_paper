## Independent checks for the archived manuscript scenario. Run after the main script.
options(stringsAsFactors = FALSE)
suppressPackageStartupMessages({
  library(Seurat)
  library(SeuratData)
  library(CellOnTools)
})
file_arg <- grep("^--file=", commandArgs(FALSE), value = TRUE)
base <- if (length(file_arg)) dirname(normalizePath(sub("^--file=", "", file_arg[1]))) else getwd()
out <- file.path(base, "pbmc3k_results")
vdir <- file.path(out, "validation")
dir.create(vdir, showWarnings = FALSE)
tab <- function(n) read.csv(file.path(out, "tables", paste0("pbmc3k_", n, ".csv")),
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
check("Package, target CL snapshot and hash integrity",
      ver$package_version == "0.2.1", ver$package_version == prov$CellOnTools_version,
      ver$ontology_release == "2026-11-13", ver$marker_release == "2026-06-08",
      prov$ontology_sha256 == ver$ontology_sha256, prov$ontology_md5 == ver$ontology_md5,
      prov$script_md5 == md5(file.path(base, "pbmc3k_cellontools_case_study.R")),
      parms$seed == 42L, parms$preserved_separately == "Platelet")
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
x <- readRDS(file.path(out, "pbmc3k_cellontools_annotated.rds"))
unfiltered <- LoadData("pbmc3k")
raw <- LoadData("pbmc3k", type = "pbmc3k.final")
raw_counts <- LayerData(unfiltered, assay = "RNA", layer = "counts")
pct <- 100 * Matrix::colSums(raw_counts[grepl("^MT-", rownames(raw_counts)), , drop = FALSE]) / Matrix::colSums(raw_counts)
features <- Matrix::colSums(raw_counts > 0)
passing <- features > 200 & features < 2500 & pct < 5
raw_qc <- tab("qc_cells")
check("Tutorial QC from raw counts and barcodes",
      ncol(unfiltered) == 2700L, sum(passing) == 2638L,
      identical(raw_qc$cell, colnames(raw_counts)), all(raw_qc$features == features),
      all(raw_qc$UMI == Matrix::colSums(raw_counts)), close_num(raw_qc$percent_mt, pct),
      all(raw_qc$tutorial_pass == passing), all(raw_qc$in_final == passing),
      setequal(colnames(raw_counts)[passing], colnames(raw)))
original <- raw[[]]
cells <- colnames(raw)
obj <- x[[]][cells, , drop = FALSE]
check("Valid object, all cells, RNA genes, and Seurat groups",
      isTRUE(validObject(x)), ncol(x) == 2638L, !anyDuplicated(colnames(x)),
      setequal(cells, colnames(x)), setequal(rownames(raw[["RNA"]]), rownames(x[["RNA"]])),
      length(unique(obj$seurat_annotations)) == 9L, nrow(x[["RNA"]]) == 13714L, DefaultAssay(x) == "RNA")
check("Original metadata, including factor levels and grouping",
      vapply(names(original), function(n) identical(original[[n]], obj[[n]]), logical(1)),
      all(as.character(Idents(x)) == as.character(x$seurat_annotations)))
cnt <- LayerData(raw, assay = "RNA", layer = "counts")
newcnt <- LayerData(x, assay = "RNA", layer = "counts")[rownames(cnt), cells]
check("Exact RNA count matrix after matching cells and genes",
      identical(dimnames(cnt), dimnames(newcnt)), Matrix::nnzero(cnt - newcnt) == 0L)

check("Published cells match raw RNA counts and final normalized expression is unchanged",
      Matrix::nnzero(raw_counts[rownames(cnt), cells] - cnt) == 0L,
      identical(LayerData(x, assay = "RNA", layer = "data"), LayerData(raw, assay = "RNA", layer = "data")))
coords <- tab("umap_coordinates")
check("Published UMAP and PCA coordinates preserved, exported UMAP aligned",
      identical(coords$cell, cells), ncol(coords) == 3L,
      identical(Embeddings(x, "umap"), Embeddings(raw, "umap")),
      identical(Embeddings(x, "pca"), Embeddings(raw, "pca")),
      close_num(as.matrix(coords[, 2:3]), Embeddings(x, "umap")[cells, ]),
      all(is.finite(as.matrix(coords[, -1]))))
rm(unfiltered, raw_counts)
check("Provenance embedded in final RDS", identical(x@misc$cellontools_case_study$parameters, parms),
      x@misc$cellontools_case_study$provenance$script_md5 == prov$script_md5)
bg <- readRDS(file.path(out, "pbmc3k_marker_backgrounds.rds"))
check("Detected and complete RNA backgrounds",
      setequal(bg$detected, rownames(cnt)[Matrix::rowSums(cnt > 0) > 0]),
      setequal(bg$assay, rownames(cnt)))
rm(raw, cnt, newcnt)
invisible(gc())
dict <- tab("reviewed_cl_dictionary")
dec <- tab("mapping_decisions")
ids <- unique(dict$cl_id)
labels <- as.character(obj$seurat_annotations)
idx <- match(labels, dict$seurat_label)
check("Nine source labels, nine active IDs and exact per-cell dictionary",
      nrow(dict) == 9L, !anyDuplicated(dict$seurat_label), length(ids) == 9L,
      all(ids %in% cl$id), !any(cl$obsolete[ids] %in% TRUE),
      all(dict$cl_label == cl$name[dict$cl_id]), all(obj$cellontools_cl_id == dict$cl_id[idx]),
      all(obj$cellontools_cl_label == dict$cl_label[idx]),
      all(obj$cellontools_cl_depth == dict$cl_depth[idx]),
      all(dict$n_cells == table(labels)[dict$seurat_label]), all(dict$n_ancestors == dict$cl_depth))
check("Direct lookup, subtype flags and archived definitions",
      sum(dict$exact_match) == 1L, dict$seurat_label[dict$exact_match] == "Platelet",
      nrow(tab("unresolved_mappings")) == 0, sum(dict$specificity_review) == 4L,
      all(ids %in% tab("cl_definition_evidence")$cl_id))
path <- file.path(out, "review", "pbmc3k_ols_mapping_candidates.rds")
cand <- readRDS(path)
audit <- readout("review", "pbmc3k_ols_candidate_audit.csv")
online <- readout("review", "pbmc3k_ols_version.csv")

ok_hits <- cand[cand$match_status == "matched", ]
check("OLS archive, status accounting and candidate-level audit",
      prov$candidate_md5 == md5(path), online$target_sha256 == ver$ontology_sha256,
      online$target_release == ver$ontology_release, all(cand$ols_release == online$ols_release),
      setequal(cand$query_original, c(dict$seurat_label, dict$query_label, dict$expanded_query)),
      all(cand$match_status %in% c("matched","no_match","rejected")), all(ok_hits$mapping_source == "ols"),
      all(ok_hits$cl_id %in% cl$id), all(ok_hits$cl_label == cl$name[ok_hits$cl_id]),
      nrow(audit) == nrow(attr(cand,"candidate_audit")),
      identical(audit$original_id, attr(cand, "candidate_audit")$original_id))
rank_recheck <- function(q, id) {
  z <- ok_hits[ok_hits$query_original == q, ]
  z$rank[match(id, z$cl_id)]
}
check("Source, historical and expanded ranks recomputed from candidate records",
      identical(unname(mapply(rank_recheck, dec$seurat_label, dec$cl_id)), dec$original_rank),
      identical(unname(mapply(rank_recheck, dec$query_label, dec$cl_id)), dec$historical_query_rank),
      identical(unname(mapply(rank_recheck, dec$expanded_query, dec$cl_id)), dec$expanded_rank),
      vapply(seq_len(nrow(dec)), function(i)
        dec$original_candidate_count[i] == sum(ok_hits$query_original == dec$seurat_label[i]), logical(1)))
nodes <- tab("cl_hierarchy_nodes")
edges <- tab("cl_hierarchy_edges")
display <- tab("cl_hierarchy_display_edges")
edgekeys <- function(d) paste(d$from, d$to)
check("Hierarchy with direct parent edges and valid figure subset",
      nrow(nodes) == 44L, nrow(edges) == 63L, setequal(nodes$id[nodes$is_query], ids),
      all(edgekeys(display) %in% edgekeys(edges)),
      mapply(function(x, y) y %in% cl$parents[[x]], edges$from, edges$to),
      all(ids %in% tab("cl_hierarchy_display_nodes")$id))
lin <- as.matrix(tab("cl_similarity_lin")[, -1])
info <- ontologySimilarity::descendants_IC(cl)
simg <- function(a, b) if (is.na(a)) NA_real_ else CLsimilarity(a, b, cl, method = "lin", information_content = info)
independent <- outer(ids, ids, Vectorize(simg))
check("All 81 Lin entries, symmetry, bounds, diagonal and monocyte common ancestor",
      close_num(lin, independent), all(abs(lin - t(lin)) < 1e-10),
      all(abs(diag(lin) - 1) < 1e-10), all(lin >= 0 & lin <= 1 + 1e-12),
      "CL:0001054" %in% tab("monocyte_common_ancestors")$cl_id,
      close_num(tab("monocyte_resnik_similarity")$resnik,
                CLsimilarity("CL:0001054", "CL:0002396", cl, method = "resnik", information_content = info)))
roll <- tab("cell_ontology_rollup")
expected <- setNames(dict$cl_id, dict$seurat_label)
expected[c("Naive CD4 T", "Memory CD4 T", "CD8 T", "B", "NK")] <- "CL:0000542"
expected[c("CD14+ Mono", "FCGR3A+ Mono")] <- "CL:0000766"
scope <- tab("rollup_unrestricted_vs_scoped")
check("Eight leukocyte IDs and separately retained platelet, all cells and four counts",
      all(obj$cellontools_rollup_id == expected[labels]), all(roll$rolled_id == expected[roll$seurat_label]),
      all(obj$cellontools_rollup_label == cl$name[obj$cellontools_rollup_id]),
      nrow(tab("rollup_counts")) == 4L, sum(tab("rollup_counts")$n_cells) == length(cells),
      all(table(obj$cellontools_rollup_id)[c("CL:0000542","CL:0000766","CL:0000451","CL:0000233")] ==
            c(1950L, 642L, 32L, 14L)))
check("All-term contrast merges dendritic cells and platelets under eukaryotic cell",
      setequal(scope$original_id[scope$changed], c("CL:0000451", "CL:0000233")),
      all(scope$unrestricted_id[scope$changed] == "CL:0000255"),
      length(unique(scope$unrestricted_id)) == 3L)
ord <- tab("rollup_order_stability")
params <- tab("rollup_parameter_stability")
check("Aligned per-ID mappings across 2 scopes, 3 minimum sizes, 6 caps and 22 orders",
      nrow(ord) == 792L, nrow(params) == 36L, all(table(ord$scope, ord$min_group_size, ord$cap) == 22L),
      all(ord$changed_vs_original == 0L),
      all(vapply(split(ord$mapping, list(ord$scope, ord$min_group_size, ord$cap)),
                 function(z) length(unique(z)) == 1L, logical(1))))

## Match the inputs of every differential-expression test to the archived gene lists.
markers <- tab("all_seurat_markers")
top <- tab("top25_seurat_markers")
genes <- split(as.character(markers$gene), markers$cluster)
check("All positive Seurat results and the top 25 genes per group",
      nrow(markers) == 3456L, nrow(top) == 225L, length(genes) == 9L, all(table(top$cluster) == 25L),
      all(markers$p_val < 0.01), all(markers$avg_log2FC >= 0.25),
      all(pmax(markers$pct.1, markers$pct.2) >= 0.25),
      vapply(names(genes), function(label) {
        z <- markers[markers$cluster == label, ]
        identical(z$gene[order(z$p_val_adj, -z$avg_log2FC)][1:25], top$gene[top$cluster == label])
      }, logical(1)))
## Second calculation of the eligible background directly from the RNA layer.
norm <- LayerData(x, assay = "RNA", layer = "data")
group_index <- match(as.character(x$seurat_annotations), names(genes))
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
      sum(audit_terms$n_rows) == nrow(db), all(term$CL_ID %in% cl$id), nrow(coverage) == 36L,
      mapply(function(kind, label, n, effective) {
        b <- get_bg(kind, label)
        n == length(b) && effective == length(intersect(b, symbols))
      }, coverage$background, coverage$seurat_label, coverage$n_genes, coverage$n_effective))
enrichment <- tab("marker_enrichment_by_annotation")
b_enr <- tab("Bcell_marker_enrichment")
compare_b <- enrichment[enrichment$Cluster == "B", ]
check("All enrichment rows, B-cell single-group analysis and top term",
      nrow(enrichment) == 674L, nrow(b_enr) == 90L, b_enr$ID[1] == "CL:0000822",
      setequal(b_enr$ID, compare_b$ID),
      close_num(b_enr$p.adjust, compare_b$p.adjust[match(b_enr$ID, compare_b$ID)]))
check("Top 100 lists, detection, eligibility and effective detected set",
      length(bg$detected) == 13713L, length(intersect(bg$detected, symbols)) == 9446L,
      nrow(tab("sensitivity_marker_inputs")) == 900L,
      all(tab("sensitivity_marker_inputs")$detected), all(tab("sensitivity_marker_inputs")$eligible))
vs <- function(n) readout("version_comparison", paste0(n, ".csv"))
verify_grid <- function(cl, hits, results, summary_, release, output_name) {
  info <- ontologySimilarity::descendants_IC(cl)
  simg <- function(a,b) CLsimilarity(a, b, cl, method = "lin", information_content = info)
  db <- CLmarkers("human", clData = cl, unresolved = "error")
  term <- unique(db[, c("CL_ID", "marker_symbol")])
  term <- term[!is.na(term$marker_symbol) & nzchar(term$marker_symbol), ]
  symbols <- unique(term$marker_symbol)
  term_genes <- split(term$marker_symbol, term$CL_ID)
  check(paste(release, "eligible marker sets and CL term labels"), setequal(symbols, bg$database),
        all(hits$ontology_release == release), all(hits$Description == cl$name[hits$ID]),
        all(results$ontology_release == release), all(summary_$ontology_release == release))
  check(paste(release, "thirteen settings, two rules, nine groups"),
        nrow(summary_) == 26L, nrow(results) == 234L,
        !anyDuplicated(results[, c("background", "top_n", "method", "seurat_label")]),
        all(summary_$n_groups == 9L))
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
  savev(stats_checks, output_name)
  check(paste(release, "independent hypergeometric probabilities, BH and filtering in 117 comparisons"),
        nrow(stats_checks) == 117L, stats_checks$same_hits, stats_checks$same_counts,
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
  check(paste(release, "representative ranking, relationship and Lin for 234 rows"), rank_ok)
  check(paste(release, "every sensitivity summary"), vapply(seq_len(nrow(summary_)), function(i) {
    z <- summary_[i, ]
    y <- results[results$background == z$background & results$top_n == z$top_n & results$method == z$method, ]
    z$n_enriched == sum(hits$background == z$background & hits$top_n == z$top_n) &&
      sum(y$same_lineage) == z$ancestor_descendant_comparable && sum(y$relationship == "exact") == z$exact_matches &&
      sum(!is.na(y$cl_id)) == z$n_with_enrichment &&
      close_num(z$median_lin, median(y$lin_to_standardized, na.rm = TRUE)) &&
      sum(y$changed_vs_main) == z$n_changed_vs_main
  }, logical(1)))
  
  invisible(TRUE)
}
hits <- tab("sensitivity_hits")
results <- tab("sensitivity_detail")
summary_ <- tab("sensitivity_summary")
verify_grid(cl, hits, results, summary_, ver$ontology_release, "enrichment_recalculation.csv")
old <- CLload(local_obo = file.path(out, "version_comparison", "cl-2026-06-08.obo"), prefer_local = TRUE,
              release = "2026-06-08", verbose = FALSE)
verify_grid(old, vs("historical_sensitivity_hits"), vs("historical_sensitivity_detail"),
            vs("historical_sensitivity_summary"), "2026-06-08", "historical_enrichment_recalculation.csv")
main <- tab("concordance_summary")
check("Figure 4B selection and significance-only contrast",
      nrow(main) == 2L, all(main$exact_matches == 1L),
      identical(main$method, c("exploratory", "pure_significance")),
      all(main$ancestor_descendant_comparable == c(9, 8)),
      all(round(main$median_lin, 3) == c(0.876, 0.793)),
      setequal(subset(tab("selection_rule_comparison"), different)$seurat_label, c("CD14+ Mono", "Memory CD4 T")))
check("Regression against the eight previously evaluated Figure 4B settings",
      all(subset(summary_, method == "exploratory" & background %in% c("database","detected"))$n_enriched ==
            c(548,674,852,1064,536,663,823,1035)),
      all(subset(summary_, method == "exploratory" & background %in% c("database","detected"))$ancestor_descendant_comparable ==
            c(8,9,8,6,8,9,9,6)))
delta <- vs("comparison_summary")
pairs <- vs("lin_pairs")
joined <- vs("enrichment")
check("Historical versus current versions with shared inputs",
      nrow(pairs) == 36L, delta$changed_lin_pairs == sum(abs(pairs$delta) > 1e-12),
      close_num(delta$max_abs_lin_change, max(abs(pairs$delta))), nrow(joined) == 674L,
      delta$added == 0, delta$removed == 0, delta$renamed_rows == 0,
      all(joined$p.adjust_current == joined$p.adjust_historical),
      all(vs("rollup")$historical == vs("rollup")$current),
      all(vs("selection")$historical == vs("selection")$current))
## Reconcile every hit across dates, including lower-ranked terms.
historical_hits <- vs("historical_sensitivity_hits")
hit_key <- function(z) with(z, paste(background, top_n, Cluster, ID, sep = "|"))
idx <- match(hit_key(hits), hit_key(historical_hits))
check("All enriched terms and their statistics across both ontology releases",
      nrow(hits) == nrow(historical_hits), !anyNA(idx), !anyDuplicated(idx),
      vapply(c("Count","geneID","GeneRatio","BgRatio","pvalue","p.adjust","qvalue","significance_rank"),
             function(n) identical(hits[[n]], historical_hits[[n]][idx]), logical(1)))
historical_hits <- historical_hits[idx, ]
changed <- function(a, b) xor(is.na(a), is.na(b)) | (!is.na(a) & !is.na(b) & a != b)
hit_changes <- data.frame(hits[, c("background","top_n","Cluster","ID")],
  old_label = historical_hits$Description, new_label = hits$Description,
  old_depth = historical_hits$cl_depth, new_depth = hits$cl_depth,
  old_rank = historical_hits$heuristic_rank, new_rank = hits$heuristic_rank,
  label_changed = changed(hits$Description, historical_hits$Description),
  depth_changed = changed(hits$cl_depth, historical_hits$cl_depth),
  rank_changed = changed(hits$heuristic_rank, historical_hits$heuristic_rank))
savev(subset(hit_changes, label_changed | depth_changed | rank_changed), "sensitivity_hit_changes.csv")
check("Label, ancestor-count and secondary rank changes outside the selected terms",
      nrow(hit_changes) == 8325L, sum(hit_changes$label_changed) == 10L,
      sum(hit_changes$depth_changed) == 101L, sum(hit_changes$rank_changed) == 6L,
      with(subset(hit_changes, rank_changed), all(old_rank > 1 & new_rank > 1 & Cluster == "DC" &
                                                  top_n == 10 & background == "eligible")))
## Trace cross-lineage overlap to the actual symbols in the main plot.
cross <- subset(enrichment, Cluster == "Naive CD4 T" & ID == "CL:1001106")
cross_genes <- strsplit(cross$geneID, "/", fixed = TRUE)[[1]]
cross_overlap <- data.frame(Cluster = cross$Cluster, ID = cross$ID, symbol = cross_genes,
                            RPL_or_RPS = grepl("^RP[LS]", cross_genes))
savev(cross_overlap, "cross_lineage_overlap.csv")
check("Naive CD4 T cross-lineage overlap with CL:1001106",
      nrow(cross) == 1L, cross$Count == 23L, sum(cross_overlap$RPL_or_RPS) == 21L,
      setequal(cross_genes, intersect(head(genes[["Naive CD4 T"]], 25L), term_genes[["CL:1001106"]])))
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
check("Same reviewed selections on the historical Figure 4B case and updated ontology",
      all(vs("sensitivity_selection")$cl_id_historical == vs("sensitivity_selection")$cl_id_current |
            (is.na(vs("sensitivity_selection")$cl_id_historical) & is.na(vs("sensitivity_selection")$cl_id_current))),
      nrow(vs("sensitivity_summary_both_releases")) == 52L)
check("Summary, cells, marker coverage and enrichment counts",
      all(tab("run_summary")$value == c(2700,2638,2638,13714,9,9,4,44,63,3456,225,674,90,13713,9446)),
      sum(tab("marker_input_coverage")$n_mapped) == 217L,
      all(table(labels)[tab("seurat_annotation_counts")$seurat_label] == tab("seurat_annotation_counts")$n_cells))
archive <- file.path(base, "..", "pbmc3k_20260608", "pbmc3k_results", "tables")
if (file.exists(file.path(archive, "pbmc3k_top25_seurat_markers.csv"))) {
  read_archive <- function(n) read.csv(file.path(archive, paste0("pbmc3k_",n,".csv")))
  figure <- read_archive("de_novo_marker_cl_annotation")
  current <- tab("exploratory_marker_cl_annotation")
  markers0 <- read_archive("all_seurat_markers")
  i <- match(figure$seurat_label, current$seurat_label)
  m <- match(paste(markers$cluster, markers$gene), paste(markers0$cluster, markers0$gene))
  check("Legacy dictionary, selected IDs and recomputed marker statistics",
        all(figure$cl_id == current$cl_id[i]), all(figure$standardized_id == current$standardized_id[i]),
        !anyNA(m), nrow(markers0) == length(m), close_num(markers$p_val_adj, markers0$p_val_adj[m]),
        close_num(markers$avg_log2FC, markers0$avg_log2FC[m]))
}
## Optional reference comparison to the previous downstream-only validation.
reference <- file.path(base, "..", "CellOnTools_0.2.0_validation")
if (file.exists(file.path(reference, "pbmc3k-input.rds"))) {
  prior <- readRDS(file.path(reference, "pbmc3k-input.rds"))
  ref <- read.csv(file.path(reference, "pbmc3k-2026-11-13-enrichment.csv"))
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
check("All 11 one-page PDF figures render with text and non-blank pixels",
      nrow(pdfcheck) == 11L, pdfcheck$pages == 1L, pdfcheck$chars > 20, pdfcheck$ink > 0.001)
check("Embedded fonts and both displayed marker sensitivity measures",
      all(pdfcheck$fonts_embedded),
      grepl("Exact ID", pdftools::pdf_text(file.path(out, "figures", "pbmc3k_marker_sensitivity.pdf"))),
      grepl("Marker database", pdftools::pdf_text(file.path(out, "figures", "pbmc3k_marker_sensitivity.pdf"))))
baseline_file <- file.path(vdir, "first_run_hashes.csv")
if (file.exists(baseline_file)) {
  first <- read.csv(baseline_file)
  first$current_md5 <- unname(tools::md5sum(file.path(out, first$file)))
  first$same <- first$current_md5 == first$md5
  savev(first, "replication.csv")
  message("Compared with first run: ", sum(first$same), " / ", nrow(first), " byte-identical CSV files.")
  if (identical(Sys.getenv("PBMC3K_CHECK_REPLICATE"), "1"))
    check("Repeated computation on this machine", nrow(first) >= 50L, !anyDuplicated(first$file), all(first$same))
}
files <- list.files(base, recursive = TRUE, full.names = TRUE)
files <- files[!grepl("/validation/|[.]log$|[.]Rproj[.]user/", files)]
savev(data.frame(path = substring(files, nchar(base) + 2L), bytes = file.size(files),
                 md5 = unname(tools::md5sum(files))), "manifest.csv")
message("ALL CHECKS PASSED: ", nrow(checks))
