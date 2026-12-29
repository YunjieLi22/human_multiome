celltype_color <- c(
  "RMC" = "#DCBCB5",
  "Marginal_cell" = "#C7DBED",
  "ISC/IDC" = "#F55A46",
  "KOC" = "#D076F9",
  "IPhC/IBC" = "#F6A3D5",
  "PC/DC" = "#DBCAE2",
  "HC" = "#00B791",
  "OSC/HeC" = "#FFD2A2",
  "RC" = "#CED28E",
  "Macrophage" = "#A98072",
  "Melanocyte" = "#FF3581",
  "SGN" = "#5165E4",
  "Glial_cell" = "#FF9F1E",
  "Fibroblats" = "#E9EDEA"
)
type_labels <- c("RMC", "MC", "ISC/IDC", "KOC", "IPhC/IBC", "PC/DC", "HC",
                 "OSC/HeC", "RC", "M", "MeC", "SGN", "GC", "Fib")
names(type_labels) <- names(celltype_color)

# The source uses different meanings for MC in the two datasets.
load_species <- function() {
  x <- readRDS("data/integrated.lognorm_pb_1_3.R4.1.rds")
  DefaultAssay(x) <- "RNA"
  lookup <- list(
    human_pcw16_17 = c(MSDC = "IPhC/IBC", MC = "Marginal_cell", SDC = "PC/DC"),
    mouse_Trex = c(MC = "Fibroblats", IC = "Macrophage", M = "Melanocyte",
                   MgC = "Marginal_cell", RtC = "RC", GC = "Glial_cell",
                   ISC = "ISC/IDC", "HeC/OSC" = "OSC/HeC")
  )
  labels <- as.character(x$celltype)
  for (id in names(lookup)) {
    map <- lookup[[id]]
    idx <- which(x$dataset == id & labels %in% names(map))
    labels[idx] <- map[labels[idx]]
  }
  x$celltype2 <- labels
  Idents(x) <- "dataset"
  list(Human = subset(x, idents = "human_pcw16_17"),
       Mouse = subset(x, idents = "mouse_Trex"))
}
