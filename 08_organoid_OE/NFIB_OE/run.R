# Run from the directory containing the outer README.
args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 1 || !args[1] %in% c("raw", "prepared", "plots"))
  stop("Choose raw, prepared or plots. See README.md for inputs.")

library(Seurat)
library(ggplot2)
for (script in list.files("NFIB_OE/analysis", pattern = "[.]R$", full.names = TRUE)) source(script)
source("NFIB_OE/figures/S4G/plot_mapping.R")
source("NFIB_OE/figures/S4I/plot_expression.R")

out <- "results/NFIB_OE"
dir.create(out, recursive = TRUE, showWarnings = FALSE)
if (args[1] != "plots") {
  if (length(args) != 3) stop("Supply the query path and reference RDS path.")
  if (args[1] == "raw") {
    query <- integrate_organoids(read_conditions(args[2]))
    saveRDS(query, file.path(out, "organoid_nfib.rds"))
  } else {
    query <- readRDS(args[2])
  }
  mapped <- map_organoids(query, readRDS(args[3]))
  saveRDS(mapped, file.path(out, "mapped.rds"))
} else {
  mapped <- readRDS(file.path(out, "mapped.rds"))
}
plot_S4G(mapped)
if (args[1] == "plots") {
  expr <- readRDS(file.path(out, "expression.rds"))
} else {
  expr <- organoid_expression(mapped$query)
  saveRDS(expr, file.path(out, "expression.rds"))
  write.csv(expr$average, file.path(out, "S4I_average.csv"))
  write.csv(expr$scaled, file.path(out, "S4I_scaled.csv"))
}
plot_S4I(expr)
