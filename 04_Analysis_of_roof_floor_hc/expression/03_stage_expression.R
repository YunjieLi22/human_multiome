library(Seurat)
library(Signac)
source("common.R")
epithelial <- c("RMC1", "RMC2", "MC", "ISC/IDC", "KOC", "MSDC", "SDC", "HC", "OSC/HeC", "RC")
path <- "data/epithelial_data_10_celltype.rds"
obj <- readRDS(if (file.exists(path)) path else "results/reh_merge.rds")
DefaultAssay(obj) <- "RNA"
Idents(obj) <- "subtype_merge"
obj$new_age <- stage(obj$new_age)

prepare <- function(direction) {
  genes <- read.csv(sprintf("results/S3J_%s.csv", direction))
  # The downregulated notebook omits MSDC cells from the expression groups.
  ct <- if (direction == "up") epithelial else setdiff(epithelial, "MSDC")
  x <- subset(obj, idents = ct)
  x$new_age <- gsub("_", "-", x$new_age)
  avg <- AverageExpression(x, features = intersect(genes$gene, rownames(x)),
                           group.by = c("new_age", "subtype_merge"),
                           assays = "RNA", layer = "data")$RNA
  z <- t(scale(t(as.matrix(avg))))
  age <- gsub("_", "-", stages)
  groups <- expand.grid(age = age, type = ct, stringsAsFactors = FALSE)
  groups <- subset(groups, !(age == "pcw10-11" & type %in% c("MC", "HC")))
  keys <- paste(groups$age, groups$type, sep = "_")
  missing <- setdiff(keys, colnames(z))
  if (length(missing)) stop("Missing groups: ", paste(missing, collapse = ", "))
  gene_type <- genes$celltype[match(rownames(z), genes$gene)]
  idx <- order(match(gene_type, epithelial))
  z <- z[idx, keys, drop = FALSE]
  z[z > 2] <- 2
  z[z < -2] <- -2
  list(z = z, gene_type = gene_type[idx], groups = groups)
}
saveRDS(lapply(c("up", "down"), prepare), "results/S3J.rds")
