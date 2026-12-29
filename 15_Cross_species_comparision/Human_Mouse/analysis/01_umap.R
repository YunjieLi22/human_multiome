library(Seurat)

# Keep the embedding and annotations supplied with the integrated object.
atlas <- readRDS("data/integrated.human.mouse.data.rds")
species <- as.character(atlas$dataset)
species[species == "human_pcw16_17"] <- "Human"
species[species == "mouse_Trex"] <- "Mouse"
stopifnot(setequal(species, c("Human", "Mouse")))
atlas$dataset <- factor(species, levels = c("Human", "Mouse"))
dir.create("results", showWarnings = FALSE)
saveRDS(atlas, "results/7H_atlas.rds")
