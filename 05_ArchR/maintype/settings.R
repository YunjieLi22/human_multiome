colors_ct <- c(
  "#3b9349", "#fffc5c", "#245f6f", "#966c5e",
  "#e38bc8", "#50bdd1", "#b358f1", "#d64a3d",
  "#bfc678", "#e4e9e5", "#f3b643"
)

names(colors_ct) <- c(
  "Hair_cell",
  "Endothelial_cell",
  "Pericyte",
  "Macrophage",
  "Melanocyte",
  "Neuron",
  "Roof_cell",
  "Glial_cell",
  "Mitotic Fib",
  "Fibroblast",
  "Floor_cell"
)

groups <- names(colors_ct)
field <- "maintype"
label <- "maintype_final"
replicate_field <- "individual"
object_file <- "all_combine.rds"
jaspar <- "JASPAR2022"
