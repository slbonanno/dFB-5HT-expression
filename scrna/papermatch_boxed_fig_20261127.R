suppressPackageStartupMessages({
  library(Seurat)
  library(ggplot2)
})
setwd("/Users/shivan/seqData/dFB-5HT-expression/scrna")
fd <- "figures/papermatch"
dir.create(fd, recursive = TRUE, showWarnings = FALSE)
glut <- readRDS("../data/objects/sarnataro_papermatch_20261127_glut.rds")

boxed <- c("5", "2")
feats <- c("cv-c", "Dop1R2", "5-HT2B", "AstA", "AstA-R1", "CG44153", "Eip93F", "EGFP-p10")
feats <- feats[feats %in% rownames(glut)]

p <- DotPlot(glut, features = feats, group.by = "glut_cluster") +
  scale_colour_viridis_c(option = "plasma") +
  labs(title = "Paper's dFB neuron markers in VGlut-positive sub-clusters", x = "Gene", y = "Glutamatergic sub-cluster") +
  theme(text = element_text(family = "Arial"), plot.title = element_text(face = "bold", size = 13),
        axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5))

lv <- levels(factor(p$data$id))
nx <- length(unique(p$data$features.plot))
for (b in boxed) {
  pos <- match(b, lv)
  if (is.na(pos)) stop("sub-cluster not found: ", b)
  p <- p + annotate("rect", xmin = 0.4, xmax = nx + 0.6, ymin = pos - 0.45, ymax = pos + 0.45,
                    fill = NA, colour = "red", linewidth = 1.2)
}

png(file.path(fd, "dotplot_paper_dFBN_markers_glutamatergic_subclusters_boxed.png"), width = 7, height = 7, units = "in", res = 300)
print(p)
dev.off()
cat("wrote", file.path(fd, "dotplot_paper_dFBN_markers_glutamatergic_subclusters_boxed.png"), "\n")
