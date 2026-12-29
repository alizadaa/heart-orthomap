# Called by integrate_panel.py. Only synthetic row IDs cross into Seurat.
suppressPackageStartupMessages({
  library(Matrix)
  library(Seurat)
})
if (packageVersion("Seurat") < "5.0.0") stop("CCAIntegration needs Seurat 5")
options(Seurat.object.assay.version = "v5", future.globals.maxSize = 64 * 1024^3)
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 2L) stop("Run via scripts/integrate_panel.py")
setwd(args[1])
seed <- as.integer(args[2])
set.seed(seed)
meta <- read.delim("cells.tsv", row.names = 1, stringsAsFactors = FALSE)
counts <- as(readMM("selected.mtx"), "CsparseMatrix")
stopifnot(ncol(counts) == nrow(meta), nrow(counts) >= 100L,
          min(table(meta$batch)) >= 50L, length(unique(meta$batch)) > 1L,
          all(meta$native > 0), all(colSums(counts) <= meta$native))
dimnames(counts) <- list(sprintf("gene%08d", seq_len(nrow(counts))), rownames(meta))
norm <- counts %*% Diagonal(x = 1e4 / meta$native)
dimnames(norm) <- dimnames(counts)
norm@x <- log1p(norm@x)
obj <- CreateSeuratObject(counts = counts, meta.data = meta, min.cells = 0, min.features = 0)
LayerData(obj[["RNA"]], layer = "data") <- norm
obj[["RNA"]] <- split(obj[["RNA"]], f = obj$batch)
VariableFeatures(obj) <- rownames(counts)
check_layers <- function(obj) {
  stopifnot(identical(colnames(obj), colnames(counts)))
  for (kind in c("counts", "data")) {
    ref <- if (kind == "counts") counts else norm
    seen <- character()
    for (layer in Layers(obj[["RNA"]], search = paste0("^", kind, "\\."))) {
      x <- LayerData(obj[["RNA"]], layer = layer)
      ids <- colnames(x)
      stopifnot(identical(rownames(x), rownames(ref)), nnzero(x - ref[, ids, drop = FALSE]) == 0)
      seen <- c(seen, ids)
    }
    stopifnot(!anyDuplicated(seen), setequal(seen, colnames(counts)))
  }
}
check_layers(obj)
obj <- ScaleData(obj, features = rownames(counts), verbose = FALSE)
obj <- RunPCA(obj, features = rownames(counts), npcs = 30L, seed.use = seed, verbose = FALSE)
stopifnot(identical(rownames(Loadings(obj[["pca"]])), rownames(counts)))
obj <- IntegrateLayers(obj, method = CCAIntegration, assay = "RNA",
  orig.reduction = "pca", new.reduction = "integrated.cca", features = rownames(counts),
  layers = Layers(obj[["RNA"]], search = "^data\\."),
  scale.layer = "scale.data", normalization.method = "LogNormalize",
  dims = 1:30, dims.to.integrate = 1:30, k.filter = NA,
  k.weight = min(60L, min(table(obj$batch)) - 1L), verbose = FALSE)
check_layers(obj)
latent <- Embeddings(obj, "integrated.cca")
stopifnot(identical(rownames(latent), rownames(meta)), ncol(latent) == 30L, all(is.finite(latent)))
write.table(cbind(id = rownames(latent), as.data.frame(latent)), "latent.tsv",
            sep = "\t", row.names = FALSE, quote = FALSE)
writeLines(capture.output(sessionInfo()), "R_sessionInfo.txt")
