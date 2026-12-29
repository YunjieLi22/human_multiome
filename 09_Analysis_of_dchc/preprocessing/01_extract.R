source("common.R")
source("preprocessing/export.R")
reh <- readRDS("data/reh_multiome_final.rds")
stopifnot(all(c("RNA", "ATAC") %in% Assays(reh)),
          all(c("batch", "age", "subtype_merge") %in% names(reh[[]])))
DefaultAssay(reh) <- "RNA"
if (inherits(reh[["RNA"]], "Assay5")) reh <- JoinLayers(reh, assay = "RNA")
paired <- intersect(colnames(reh[["RNA"]]), colnames(reh[["ATAC"]]))
m <- reh[[]][paired, , drop = FALSE]
ids <- paired[m$subtype_merge %in% c("SDC", "MSDC", "HC")]
stopifnot(length(ids) > 0, !anyDuplicated(ids))
x <- subset(reh, cells = ids)
x$lineage <- ifelse(x$subtype_merge == "HC", "hc", "dc")
age_map <- c(pcw10 = "11", pcw11 = "11", pcw10_11 = "11", pcw14 = "14",
             pcw16 = "16", pcw17 = "16", pcw16_17 = "16")
x$stage <- unname(age_map[as.character(x$age)])
stopifnot(!anyNA(x$stage), setequal(x$stage, names(stages)))
if ("newtype" %in% names(x[[]])) x$newtype <- NULL
if ("newtype_final" %in% names(x[[]])) x$newtype_final <- NULL
counts <- table(factor(x$stage, names(stages)), factor(x$lineage, c("dc", "hc")))
print(counts)
if (any(counts == 0)) warning("Empty lineage-stage subsets will be skipped")
write.csv(as.data.frame(counts), "results/input_counts.csv", row.names = FALSE)
if (!"data" %in% Layers(x[["RNA"]])) x <- NormalizeData(x)
export_round(x, "lineage")
