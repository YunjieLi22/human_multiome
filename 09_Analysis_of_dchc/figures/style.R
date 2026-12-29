library(ggplot2)
cols_dchc = c("#00c7d7", "#009a44", "#f3e85e", "#188ac0", "#cbeefa","#9f6a5d", "#e34036", "#85f846", "#ee8fcc", "#919191" )
names(cols_dchc) = c( "Lateral_Pro" , "DC" , "OPC" ,  "IPhC_IBC"  ,"IPC",  "Medial_Pro" ,"IHC"  , "OHC" , "intermediate_OHC", "intermediate_IHC")
display <- c(Lateral_Pro = "Lateral Pro", OPC = "PC", DC = "DC", OHC = "OHC",
             intermediate_OHC = "Intermediate OHC", Medial_Pro = "Medial Pro",
             IPhC_IBC = "IBC", IPC = "IPhC", IHC = "IHC", intermediate_IHC = "Intermediate IHC")
coords <- function(x) {
  xy <- Embeddings(x, "umap")[colnames(x), 1:2, drop = FALSE]
  data.frame(x = xy[, 1], y = xy[, 2], type = factor(x$newtype_final, levels = types),
             age = factor(x$stage, names(stages), labels = unname(stages)))
}
save_panel <- function(p, name, w, h) {
  ggsave(file.path("results/figures", paste0(name, ".pdf")), plot = p,
         width = w, height = h, bg = "white")
}

save_pair <- function(a, b, name, vertical, width, height) {
  pdf(file.path("results/figures", paste0(name, ".pdf")), width, height)
  on.exit(dev.off())
  grid::grid.newpage()
  grid::pushViewport(grid::viewport(layout = if (vertical) grid::grid.layout(2, 1) else grid::grid.layout(1, 2)))
  print(a, vp = grid::viewport(layout.pos.row = 1, layout.pos.col = 1))
  print(b, vp = grid::viewport(layout.pos.row = if (vertical) 2 else 1,
                               layout.pos.col = if (vertical) 1 else 2))
  grid::popViewport()
}
