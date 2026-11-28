suppressPackageStartupMessages({
  library(Seurat)
  library(dplyr)
  library(ggplot2)
})
setwd("/Users/shivan/seqData/dFB-5HT-expression/scrna")
res_dir  <- "/Volumes/Lexar/sarnataro-2023/results"
fd       <- "figures/papermatch"
td       <- "tables/papermatch"
obj_file <- "../data/objects/sarnataro_papermatch_20261127.rds"
for (d in c(fd, td, dirname(obj_file))) dir.create(d, recursive = TRUE, showWarnings = FALSE)

min_umi <- 800; max_umi <- 10000; min_genes <- 200; max_genes <- 5000
n_var <- 10000; n_dims <- 50; cluster_res <- 0.2
glut_var <- 150; glut_dims <- 30; glut_res_main <- 0.2; glut_res_sweep <- c(0.2, 0.3, 0.5, 0.8, 1.0)
cut_vglut <- 2; cut_egfp <- 2

rec_5ht <- c("5-HT1A", "5-HT1B", "5-HT2A", "5-HT2B", "5-HT7")
rec_oct <- c("Oamb", "Octalpha2R", "Octbeta1R", "Octbeta2R", "Octbeta3R", "Oct-TyrR")
paper_dfb <- c("cv-c", "Dop1R2", "5-HT2B", "AstA", "AstA-R1", "CG44153", "Eip93F")

sample_map <- data.frame(
  run = paste0("SRR280538", c(40, 42, 43, 44, 45, 46, 47, 48, 49, 50)),
  sorted = c("EGFP+", "EGFP+", "EGFP-", "EGFP+", "EGFP-", "EGFP+", "EGFP-", "EGFP+", "EGFP-", "EGFP+"),
  condition = c("Sleep-deprived", "Rested", "Sleep-deprived", "Sleep-deprived", "Rested",
                "Rested", "Sleep-deprived", "Sleep-deprived", "Rested", "Rested"),
  batch = c("C", "C", "B", "B", "B", "B", "A", "A", "A", "A"), stringsAsFactors = FALSE)

read_solo <- function(d) {
  f <- list.files(d, full.names = TRUE)
  path <- function(pat) f[grep(pat, basename(f))[1]]
  op <- function(p) if (grepl("\\.gz$", p)) gzfile(p) else p
  bc <- readLines(op(path("^barcodes")))
  ft <- read.delim(op(path("^(features|genes)")), header = FALSE, stringsAsFactors = FALSE)
  m <- as(Matrix::readMM(op(path("^matrix"))), "CsparseMatrix")
  rownames(m) <- make.unique(ft[[2]]); colnames(m) <- bc
  m
}

arial <- theme(text = element_text(family = "Arial"), plot.title = element_text(face = "bold", size = 13))
save_png <- function(p, name, w, h) {
  png(file.path(fd, name), width = w, height = h, units = "in", res = 300)
  print(p); dev.off(); cat("wrote", name, "\n")
}
dot <- function(o, feats, group, title, xlab, ylab, name, w, h) {
  miss <- setdiff(feats, rownames(o))
  if (length(miss)) cat("not in data, skipped for", name, ":", paste(miss, collapse = ", "), "\n")
  p <- DotPlot(o, features = feats[feats %in% rownames(o)], group.by = group) +
    scale_colour_viridis_c(option = "plasma") + labs(title = title, x = xlab, y = ylab) + arial +
    theme(axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5))
  save_png(p, name, w, h); invisible(p)
}
darken <- function(cols, f = 0.55) { m <- col2rgb(cols) / 255 * f; rgb(m[1, ], m[2, ], m[3, ]) }
umap_lab <- function(o, group, title, name, pt = 0.4, w = 6.5, h = 7) {
  e <- as.data.frame(Embeddings(o, "umap")); names(e) <- c("x", "y")
  e$g <- as.character(o[[group, drop = TRUE]])
  lv <- sort(unique(e$g)); lv <- lv[order(suppressWarnings(as.numeric(lv)), lv)]
  cols <- setNames(scales::hue_pal()(length(lv)), lv)
  cen <- e %>% group_by(g) %>% summarise(x = median(x), y = median(y), .groups = "drop")
  p <- ggplot(e, aes(x, y, colour = g)) + geom_point(size = pt) + scale_colour_manual(values = cols, guide = "none") +
    geom_label(data = cen, aes(x, y, label = g), inherit.aes = FALSE, size = 6, fontface = "bold", label.size = 0,
               fill = scales::alpha(cols[cen$g], 0.28), colour = darken(cols[cen$g])) +
    labs(title = title, x = "UMAP 1", y = "UMAP 2") + theme_minimal(base_family = "Arial", base_size = 13) +
    theme(plot.title = element_text(face = "bold", size = 13))
  save_png(p, name, w, h)
}

objs <- list()
for (i in seq_len(nrow(sample_map))) {
  r <- sample_map$run[i]
  o <- CreateSeuratObject(read_solo(file.path(res_dir, r, "Solo.out", "Gene", "filtered")), project = r, min.cells = 0, min.features = 0)
  o$run <- r; o$sorted <- sample_map$sorted[i]; o$condition <- sample_map$condition[i]; o$batch <- sample_map$batch[i]
  objs[[r]] <- o
}
obj <- merge(objs[[1]], objs[-1], add.cell.ids = names(objs))
if (packageVersion("Seurat") >= "5.0.0") obj <- JoinLayers(obj)
obj[["pct_mito"]] <- PercentageFeatureSet(obj, pattern = "^mt:")
n_raw <- table(obj$run)
obj <- subset(obj, subset = nCount_RNA >= min_umi & nCount_RNA <= max_umi & nFeature_RNA >= min_genes & nFeature_RNA <= max_genes)
n_qc <- table(obj$run)
egfp_gene <- grep("EGFP", rownames(obj), value = TRUE)[1]
cnt <- GetAssayData(obj, layer = "counts")
keep_always <- c(rec_5ht, rec_oct, paper_dfb, egfp_gene, "elav", "nSyb", "VGlut")
obj <- subset(obj, features = rownames(cnt)[Matrix::rowSums(cnt > 0) >= 3 | rownames(cnt) %in% keep_always])
rm(cnt)
cat("cells after QC (no mitochondrial filter):", ncol(obj), " genes:", nrow(obj), "\n")

obj <- NormalizeData(obj)
obj <- FindVariableFeatures(obj, nfeatures = n_var)
obj <- ScaleData(obj, vars.to.regress = "batch")
obj <- RunPCA(obj, npcs = n_dims, verbose = FALSE)
obj <- FindNeighbors(obj, dims = 1:n_dims)
obj <- FindClusters(obj, resolution = cluster_res)
obj <- RunUMAP(obj, dims = 1:n_dims)

dat <- GetAssayData(obj, layer = "data")
ex <- function(g) if (g %in% rownames(dat)) as.numeric(dat[g, ]) else rep(0, ncol(obj))
obj$egfp_ln <- ex(egfp_gene)
obj$egfp_reads <- as.numeric(GetAssayData(obj, layer = "counts")[egfp_gene, ])
neuron <- ex("elav") > 0 & ex("nSyb") > 0
obj$glutamatergic <- neuron & ex("VGlut") > cut_vglut
obj$R23E10_neuron <- neuron & ex("AstA-R1") > 0 & obj$egfp_ln > cut_egfp
obj$R23E10_relaxed <- neuron & ex("AstA-R1") > 0 & obj$egfp_ln > 0
cat("neurons (elav and nSyb detected):", sum(neuron), "\n")
cat("glutamatergic (VGlut >", cut_vglut, "):", sum(obj$glutamatergic), "\n")
cat("R23E10 neurons (AstA-R1 detected, EGFP >", cut_egfp, "):", sum(obj$R23E10_neuron), "\n")
cat("R23E10 neurons, relaxed (EGFP >0):", sum(obj$R23E10_relaxed), "\n")
print(table(obj$sorted, obj$R23E10_neuron))

glut <- subset(obj, cells = colnames(obj)[obj$glutamatergic])
glut <- FindVariableFeatures(glut, nfeatures = glut_var)
glut <- ScaleData(glut, vars.to.regress = "batch")
glut <- RunPCA(glut, npcs = glut_dims, verbose = FALSE)
glut <- FindNeighbors(glut, dims = 1:glut_dims)
for (r in glut_res_sweep) {
  glut <- FindClusters(glut, resolution = r, verbose = FALSE)
  glut[[paste0("glut_res_", r)]] <- as.character(glut$seurat_clusters)
}
glut <- RunUMAP(glut, dims = 1:glut_dims)
glut$glut_cluster <- glut[[paste0("glut_res_", glut_res_main), drop = TRUE]]
Idents(glut) <- "glut_cluster"

gdat <- GetAssayData(glut, layer = "data")
gx <- function(g) if (g %in% rownames(gdat)) as.numeric(gdat[g, ]) else rep(NA_real_, ncol(glut))
sweep_rows <- list()
for (r in glut_res_sweep) {
  cl <- glut[[paste0("glut_res_", r), drop = TRUE]]
  d <- data.frame(cl = cl, flag = glut$R23E10_neuron, pos = glut$sorted == "EGFP+", egfp = glut$egfp_reads > 0)
  for (g in c(paper_dfb, egfp_gene)) d[[g]] <- gx(g)
  tab <- d %>% group_by(cl) %>% summarise(cells = n(), R23E10_cells = sum(flag), pct_R23E10 = round(100 * mean(flag), 1),
    pct_from_EGFPpos_runs = round(100 * mean(pos)), pct_with_EGFP_reads = round(100 * mean(egfp)),
    across(all_of(c(paper_dfb, egfp_gene)), ~ round(mean(.x), 2), .names = "mean_{.col}"), .groups = "drop") %>%
    mutate(resolution = r) %>% arrange(desc(pct_R23E10))
  sweep_rows[[as.character(r)]] <- tab
}
sweep <- bind_rows(sweep_rows)
write.csv(sweep, file.path(td, "glutamatergic_cluster_summary_all_resolutions.csv"), row.names = FALSE)

pick <- function(r) {
  t <- sweep %>% filter(resolution == r, cells >= 20) %>% arrange(desc(R23E10_cells))
  as.character(t$cl[1])
}
dfb_cl <- pick(glut_res_main)
glut$dFBN <- glut$glut_cluster == dfb_cl
obj$dFBN <- colnames(obj) %in% colnames(glut)[glut$dFBN]
obj$dfb_label <- ifelse(obj$dFBN, "dFB neuron cluster", "all other cells")
obj$glut_cluster <- NA_character_
obj$glut_cluster[colnames(glut)] <- glut$glut_cluster
cat("\nPrimary glutamatergic resolution:", glut_res_main, " dFB neuron cluster:", dfb_cl, " cells:", sum(obj$dFBN), "\n")
cat("Glutamatergic sub-clusters at the primary resolution:\n")
print(as.data.frame(sweep %>% filter(resolution == glut_res_main)))
cat("\nDFB cluster picked at each resolution (by R23E10-neuron count):\n")
for (r in glut_res_sweep) {
  cl <- pick(r); s <- sweep %>% filter(resolution == r, cl == !!cl)
  cat("  res", r, ": cluster", cl, " cells", s$cells, " R23E10 cells", s$R23E10_cells, " mean 5-HT2B", s$`mean_5-HT2B`, "\n")
}
saveRDS(obj, obj_file); saveRDS(glut, sub("\\.rds$", "_glut.rds", obj_file))

md <- obj@meta.data
umap_lab(obj, "seurat_clusters", "All cells: clusters", "umap_clusters.png")
p <- DimPlot(obj, cells.highlight = WhichCells(obj, expression = sorted == "EGFP+"), cols.highlight = "#0D0887", cols = "grey85", sizes.highlight = 0.5) +
  NoLegend() + labs(title = "Cells from EGFP-positive runs (dark blue)") + arial
save_png(p, "umap_EGFP_positive_runs.png", 6, 6.5)
p <- DimPlot(obj, group.by = "condition", cols = c("Rested" = "#0D0887", "Sleep-deprived" = "#F89441"), pt.size = 0.4) +
  labs(title = "Rested versus sleep-deprived") + arial + theme(legend.position = "bottom")
save_png(p, "umap_condition.png", 6, 6.5)
p <- DimPlot(obj, group.by = "batch", pt.size = 0.4) + labs(title = "Replicate batch (inferred from run order)") + arial + theme(legend.position = "bottom")
save_png(p, "umap_batch.png", 6, 6.5)
p <- FeaturePlot(obj, egfp_gene, order = TRUE, pt.size = 0.4) + scale_colour_viridis_c(option = "plasma", name = "log-normalised") +
  labs(title = "EGFP transgene expression") + arial + theme(legend.position = "bottom")
save_png(p, "umap_EGFP_expression.png", 6, 6.5)
p <- FeaturePlot(obj, "nCount_RNA", order = TRUE, pt.size = 0.4) + scale_colour_viridis_c(option = "plasma", name = "UMIs per cell") +
  labs(title = "UMIs per cell") + arial + theme(legend.position = "bottom")
save_png(p, "umap_UMIs_per_cell.png", 6, 6.5)

Idents(obj) <- "seurat_clusters"
mk <- FindAllMarkers(obj, only.pos = TRUE, min.pct = 0.25, logfc.threshold = 0.5, max.cells.per.ident = 300)
write.csv(mk, file.path(td, "markers_all_clusters.csv"), row.names = FALSE)
top <- mk %>% group_by(cluster) %>% slice_max(avg_log2FC, n = 3, with_ties = FALSE) %>% ungroup() %>% arrange(cluster)
dot(obj, unique(top$gene), "seurat_clusters", "Top 3 marker genes per cluster (all cells)", "Gene", "Cluster", "dotplot_top_markers_per_cluster.png", 20, 8)
dot(obj, rec_5ht, "seurat_clusters", "Serotonin (5-HT) receptor expression by cluster (all cells)", "5-HT receptor gene", "Cluster", "dotplot_5HT_receptors_all_clusters.png", 6, 8)

hd <- bind_rows(
  data.frame(gene = "VGlut (cutoff 2)", value = ex("VGlut")[neuron]),
  data.frame(gene = "EGFP (cutoff 2)", value = obj$egfp_ln[neuron & ex("AstA-R1") > 0])) %>% filter(value > 0)
p <- ggplot(hd, aes(value)) + geom_histogram(bins = 60, fill = "#0D0887") +
  geom_vline(xintercept = 2, colour = "#F89441", linewidth = 1) + facet_wrap(~gene, scales = "free_y") +
  labs(title = "Log-normalised expression among cells with elav and nSyb (EGFP: also AstA-R1)", x = "Log-normalised expression (cells with expression above 0)", y = "Cells") +
  theme_minimal(base_family = "Arial", base_size = 12) + theme(plot.title = element_text(face = "bold", size = 12))
save_png(p, "hist_cutoffs_VGlut_EGFP.png", 9, 4)

p <- DimPlot(obj, cells.highlight = colnames(obj)[obj$R23E10_neuron], cols.highlight = "#D55E00", cols = "grey85", sizes.highlight = 1) +
  NoLegend() + labs(title = "R23E10 neurons by the paper's rule (orange)") + arial
save_png(p, "umap_R23E10_neurons_all_cells.png", 6, 6.5)

umap_lab(glut, "glut_cluster", "VGlut-positive neurons re-clustered", "umap_glutamatergic_subclusters.png", pt = 0.6)
p <- DimPlot(glut, cells.highlight = colnames(glut)[glut$R23E10_neuron], cols.highlight = "#D55E00", cols = "grey85", sizes.highlight = 1) +
  NoLegend() + labs(title = "R23E10 neurons among VGlut-positive cells (orange)") + arial
save_png(p, "umap_glutamatergic_R23E10_neurons.png", 6, 6.5)
dot(glut, c(paper_dfb, egfp_gene), "glut_cluster", "Paper's dFB neuron markers in VGlut-positive sub-clusters", "Gene", "Glutamatergic sub-cluster", "dotplot_paper_dFBN_markers_glutamatergic_subclusters.png", 7, 7)

p <- DimPlot(obj, cells.highlight = colnames(obj)[obj$dFBN], cols.highlight = "#D55E00", cols = "grey85", sizes.highlight = 1) +
  NoLegend() + labs(title = paste0("dFB neuron cluster (glutamatergic sub-cluster ", dfb_cl, ") highlighted")) + arial
save_png(p, "umap_dFBN_highlight.png", 6, 6.5)

p <- dot(obj, c(rec_5ht, rec_oct), "dfb_label", "Serotonin (5-HT) and octopamine receptors: dFB neuron cluster versus all other cells",
         "Receptor gene (5-HT receptors, then octopamine receptors as reference)", NULL, "dotplot_5HT_octopamine_dFBN_vs_other.png", 8, 4)
write.csv(p$data, file.path(td, "receptors_dFBN_vs_other.csv"), row.names = FALSE)

de_one <- function(o, label, genes) {
  Idents(o) <- "dfb_label"
  genes <- genes[genes %in% rownames(o)]
  r <- FindMarkers(o, ident.1 = "dFB neuron cluster", ident.2 = "all other cells", features = genes, logfc.threshold = 0, min.pct = 0, test.use = "wilcox")
  r$gene <- rownames(r); r$comparison <- label; r
}
glut$dfb_label <- obj$dfb_label[colnames(glut)]
de <- bind_rows(de_one(obj, "dFB cluster vs all other cells", c(rec_5ht, rec_oct)),
                de_one(glut, "dFB cluster vs other VGlut-positive cells", c(rec_5ht, rec_oct)))
write.csv(de, file.path(td, "receptor_DE_dFBN.csv"), row.names = FALSE)
cat("\nReceptor differential expression (log2FC > 0 means higher in the dFB cluster):\n")
print(de %>% select(comparison, gene, avg_log2FC, pct.1, pct.2, p_val_adj) %>% mutate(across(where(is.numeric), ~ signif(.x, 3))))

det <- data.frame(gene = c(rec_5ht, paper_dfb, egfp_gene))
det <- det[det$gene %in% rownames(obj), , drop = FALSE]
dd <- GetAssayData(obj, layer = "counts")
det$pct_dFBN <- round(sapply(det$gene, function(g) 100 * mean(dd[g, obj$dFBN] > 0)), 1)
det$pct_other <- round(sapply(det$gene, function(g) 100 * mean(dd[g, !obj$dFBN] > 0)), 1)
cat("\nPercent of cells with the gene detected:\n"); print(det)
write.csv(det, file.path(td, "detection_dFBN_vs_other.csv"), row.names = FALSE)

cl_tab <- md %>% group_by(seurat_clusters) %>% summarise(cells = n(), pct_from_EGFPpos_runs = round(100 * mean(sorted == "EGFP+")),
  pct_with_EGFP_reads = round(100 * mean(egfp_reads > 0)), pct_R23E10_neurons = round(100 * mean(R23E10_neuron), 1), .groups = "drop")
write.csv(cl_tab, file.path(td, "cluster_summary.csv"), row.names = FALSE)

md <- obj@meta.data
runs <- sample_map$run
per_run <- data.frame(run = runs, sorted = sample_map$sorted, condition = sample_map$condition,
  cells_raw = as.integer(n_raw[runs]), cells_after_QC = as.integer(n_qc[runs]),
  dFBN_cells = as.integer(table(factor(md$run[md$dFBN], levels = runs))),
  R23E10_neurons = as.integer(table(factor(md$run[md$R23E10_neuron], levels = runs))),
  pct_cells_with_EGFP_reads = round(sapply(runs, function(r) 100 * mean(md$egfp_reads[md$run == r] > 0)), 1))
write.csv(per_run, file.path(td, "per_run_summary.csv"), row.names = FALSE)
cat("\nPer-run summary:\n"); print(per_run)

lt <- theme_minimal(base_family = "Arial", base_size = 12) + theme(plot.title = element_text(face = "bold", size = 12),
      axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5), legend.position = "bottom")
cond_cols <- c("Rested" = "#0D0887", "Sleep-deprived" = "#F89441")
p <- ggplot(per_run, aes(run, dFBN_cells, fill = condition)) + geom_col() + scale_fill_manual(values = cond_cols, name = NULL) +
  labs(title = "dFB neuron cluster: cells per run", x = "Run (SRA accession)", y = "Cells in the dFB neuron cluster") + lt
save_png(p, "qc_dFBN_cells_per_run.png", 6, 5.5)
p <- ggplot(md, aes(run, nCount_RNA, fill = sorted)) + geom_violin(scale = "width") + scale_y_log10() +
  scale_fill_manual(values = c("EGFP+" = "#0D0887", "EGFP-" = "#F89441"), name = "FACS fraction", labels = c("EGFP+" = "EGFP positive", "EGFP-" = "EGFP negative")) +
  labs(title = "UMIs per cell in each run (after QC)", x = "Run (SRA accession)", y = "UMIs per cell (log scale)") + lt
save_png(p, "qc_UMIs_per_cell_by_run.png", 6, 5.5)
p <- ggplot(per_run, aes(run, pct_cells_with_EGFP_reads, fill = sorted)) + geom_col() +
  scale_fill_manual(values = c("EGFP+" = "#0D0887", "EGFP-" = "#F89441"), name = "FACS fraction", labels = c("EGFP+" = "EGFP positive", "EGFP-" = "EGFP negative")) +
  labs(title = "Cells with EGFP transgene reads, by run", x = "Run (SRA accession)", y = "Percent of cells with EGFP reads") + lt
save_png(p, "qc_EGFP_detection_by_run.png", 6, 5.5)

cat("\nTotals: cells", ncol(obj), " clusters", length(unique(obj$seurat_clusters)), " pct from EGFP+ runs", round(100 * mean(obj$sorted == "EGFP+"), 1), "\n")
cat("dFB cluster: cells", sum(obj$dFBN), " rested", sum(obj$dFBN & obj$condition == "Rested"), " sleep-deprived", sum(obj$dFBN & obj$condition == "Sleep-deprived"),
    " pct with EGFP reads", round(100 * mean(obj$egfp_reads[obj$dFBN] > 0), 1), "\n")
cat("done\n")
