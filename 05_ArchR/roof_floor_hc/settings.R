# REH covers roof and floor epithelial populations and hair cells.
colors_ct <- c(
  RMC1 = "#ff9896", RMC2 = "#c49c94", RPC = "#99df8a", "Mitotic RPC" = "#28a3ff",
  MPC = "#15becf", MC = "#afc7e8", FPC = "#ff7f0f", "Mitotic FPC" = "#1f76b3",
  "ISC/IDC" = "#d72929", KOC = "#ab40fc", MSDC = "#e377c3", SDC = "#c4b0d5",
  HC = "#289e67", "OSC/HeC" = "#ffbb78", RC = "#b6bd61"
)
groups <- names(colors_ct)
field <- "subtype"
label <- "subtype_merge"
replicate_field <- "Sample"
object_file <- "reh_combine_new.rds"
jaspar <- "JASPAR2020"
