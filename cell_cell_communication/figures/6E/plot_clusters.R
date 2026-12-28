# Figure 6E | LR cluster dot plot
# Use the k = 12 means from the pooled analysis.

# 01 | Cluster dot plot function ----
create_cluster_dotplot <- function(
    prob_cluster_means,
    expression_cluster_means,
    title = "Cluster-level Cell-Cell Communication",
    save_path,
    width = 8.5,
    height = 5) {

  dir.create(dirname(save_path), showWarnings = FALSE, recursive = TRUE)

  # Map communication probability to color.
  col_fun <- colorRamp2(
    breaks = c(0, 0.01, 0.05, 0.1, 0.2, 0.3),
    colors = c(
      "#535aa7", "#8ad0a4", "#eded92",
      "#fdb163", "#eb6045", "#a60a43"
    )
  )

  # Map positive expression to four point sizes.
  calculate_dot_sizes <- function(expr_mat) {

    size_mat <- expr_mat

    size_mat[expr_mat == 0] <- 0
    size_mat[expr_mat > 0 & expr_mat <= 2] <- 1.0
    size_mat[expr_mat > 2 & expr_mat <= 4] <- 1.2
    size_mat[expr_mat > 4 & expr_mat <= 5] <- 1.35
    size_mat[expr_mat > 5] <- 1.5

    return(size_mat)
  }

  dot_size_matrix <- calculate_dot_sizes(expression_cluster_means)

  hp <- Heatmap(
    prob_cluster_means,
    name = "Probability",

    heatmap_legend_param = list(
      title = "Probability",
      at = c(0, 0.01, 0.05, 0.1, 0.2, 0.3),
      labels = c("0", "0.01", "0.05", "0.1", "0.2", "0.3")
    ),

    col = col_fun,
    rect_gp = gpar(type = "none"),

    cell_fun = function(j, i, x, y, width, height, fill) {

      grid.rect(
        x = x, y = y,
        width = width, height = height,
        gp = gpar(col = "grey", fill = NA)
      )

      expr_val <- expression_cluster_means[i, j]
      prob_val <- prob_cluster_means[i, j]
      dot_size <- dot_size_matrix[i, j]

      # Omit points with zero expression.
      if(expr_val > 0) {
        grid.circle(
          x = x,
          y = y,
          r = dot_size * unit(2, "mm"),
          gp = gpar(
            fill = col_fun(prob_val),
            col = "black"
          )
        )
      }
    },

    cluster_rows = TRUE,
    cluster_columns = FALSE,
    show_row_names = TRUE,
    row_names_gp = gpar(fontsize = 10),
    column_names_gp = gpar(fontsize = 7),
    column_names_rot = 45,

    border = "black",
    show_parent_dend_line = FALSE,

    row_title = "Clusters",
    column_title = title,

    gap = unit(2, "mm")
  )

  # Match legend symbols to the four expression bins.
  lgd_list <- list(
    Legend(
      labels = c("0-2", "2-4", "4-5", ">5"),
      title = "Expression Level",

      graphics = list(

        function(x, y, w, h) {
          grid.circle(
            x = x, y = y,
            r = 1.0 * unit(2, "mm"),
            gp = gpar(fill = "black")
          )
        },

        function(x, y, w, h) {
          grid.circle(
            x = x, y = y,
            r = 1.2 * unit(2, "mm"),
            gp = gpar(fill = "black")
          )
        },

        function(x, y, w, h) {
          grid.circle(
            x = x, y = y,
            r = 1.35 * unit(2, "mm"),
            gp = gpar(fill = "black")
          )
        },

        function(x, y, w, h) {
          grid.circle(
            x = x, y = y,
            r = 1.5 * unit(2, "mm"),
            gp = gpar(fill = "black")
          )
        }
      )
    )
  )

  pdf(
    save_path,
    width = width,
    height = height
  )

  draw(
    hp,
    annotation_legend_list = lgd_list
  )

  dev.off()

  cat("聚类水平dotplot已保存到:", save_path, "\n")

  return(hp)
}

# 02 | Original k = 12 PDF call ----
cluster_dotplot <- create_cluster_dotplot(
  prob_cluster_means,
  expression_cluster_means,
  title = "Cluster-level Cell-Cell Communication",
  save_path = "E:/human multiome/pictures/new/cellchat/cluster_dotplot_k12.pdf",
  width = 8.5,
  height = 7
)
