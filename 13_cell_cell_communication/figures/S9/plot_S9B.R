# Figure S9B | Individual LR dot plot
# Use the filtered pooled probability and expression matrices.

# 01 | Dot plot function ----
create_dot_heatmap_pdf_final <- function(prob_matrix, expression_matrix,
                                         title = "Cell-Cell Communication",
                                         save_path = "E:/human multiome/pictures/new/cellchat/allLR_dotplot_new.pdf",
                                         width = 10, height = 16) {

  dir.create(dirname(save_path), showWarnings = FALSE, recursive = TRUE)

  # Map communication probability to color.
  col_fun <- colorRamp2(
    breaks = c(0, 0.01, 0.05, 0.1, 0.2, 0.3),
    colors = c("#535aa7", "#8ad0a4", "#eded92", "#fdb163", "#eb6045", "#a60a43")
  )

  # Map expression to six point sizes.
  calculate_dot_sizes <- function(expr_mat) {
    size_mat <- expr_mat
    size_mat[expr_mat == 0] <- 0
    size_mat[expr_mat > 0 & expr_mat <= 1] <- 0.6
    size_mat[expr_mat > 1 & expr_mat <= 2] <- 0.7
    size_mat[expr_mat > 2 & expr_mat <= 3] <- 0.8
    size_mat[expr_mat > 3 & expr_mat <= 4] <- 1.0
    size_mat[expr_mat > 4 & expr_mat <= 5] <- 1.2

    size_mat[expr_mat > 5] <- 1.5
    return(size_mat)
  }

  dot_size_matrix <- calculate_dot_sizes(expression_matrix)

  # Use the same point sizes in the legend.
  lgd_list = list(
    Legend(labels = c("0-1", "1-2", "2-3", "3-4", "4-5", ">5"),
           title = "Expression Level",
           graphics = list(
             function(x, y, w, h) grid.circle(x = x, y = y, r = 0.6 * unit(2, "mm"),
                                              gp = gpar(fill = "black")),
             function(x, y, w, h) grid.circle(x = x, y = y, r = 0.7 * unit(2, "mm"),
                                              gp = gpar(fill = "black")),
             function(x, y, w, h) grid.circle(x = x, y = y, r = 0.8 * unit(2, "mm"),
                                              gp = gpar(fill = "black")),
             function(x, y, w, h) grid.circle(x = x, y = y, r = 1.0 * unit(2, "mm"),
                                              gp = gpar(fill = "black")),
             function(x, y, w, h) grid.circle(x = x, y = y, r = 1.2 * unit(2, "mm"),
                                              gp = gpar(fill = "black")),
             function(x, y, w, h) grid.circle(x = x, y = y, r = 1.5 * unit(2, "mm"),
                                              gp = gpar(fill = "black")))
    )
  )

  hp <- Heatmap(
    prob_matrix,
    name = "Probability",
    heatmap_legend_param = list(
      title = "Probability",
      at = c(0, 0.01, 0.05, 0.1, 0.2, 0.3),
      labels = c("0", "0.01", "0.05", "0.1", "0.2", "0.3")
    ),
    col = col_fun,
    rect_gp = gpar(type = "none"),

    cell_fun = function(j, i, x, y, width, height, fill) {
      grid.rect(x = x, y = y, width = width, height = height,
                gp = gpar(col = "grey", fill = NA))

      expr_val <- expression_matrix[i, j]
      prob_val <- prob_matrix[i, j]
      dot_size <- dot_size_matrix[i, j]

      # Omit points with zero expression.
      if(expr_val > 0) {
        grid.circle(x = x, y = y,
                    r = dot_size * unit(2, "mm"),
                    gp = gpar(fill = col_fun(prob_val), col = "black"))
      }
    },

    cluster_rows = TRUE,
    cluster_columns = FALSE,
    show_row_names = TRUE,
    show_column_names = TRUE,
    row_names_gp = gpar(fontsize = 6),
    column_names_gp = gpar(fontsize = 8),
    column_names_rot = 80,

    border = "black",
    show_parent_dend_line = FALSE,

    column_title = title,

    gap = unit(0, "mm")
  )

  pdf(save_path, width = width, height = height)
  draw(hp, annotation_legend_list = lgd_list)
  dev.off()

  cat("热图已保存到:", save_path, "\n")
  cat("文件尺寸:", width, "x", height, "inches\n")
}

# 02 | circlize and original PDF calls ----
library(circlize)
create_dot_heatmap_pdf_final(prob_final, expression_final,
                             save_path = "E:/human multiome/pictures/new/cellchat/allLR_dotplot.pdf")
create_dot_heatmap_pdf_final(prob_final, expression_final,
                             save_path = "E:/human multiome/pictures/new/cellchat/allLR_dotplot_new.pdf")
