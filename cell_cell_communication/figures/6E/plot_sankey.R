# Figure 6E | Cluster-to-pathway Sankey diagram
# Use the pooled k = 12 cluster table.

# 01 | Select six clusters and plot pathway counts ----
cluster_k12 <- final_cluster_table_k12
cluster_subset = cluster_k12[cluster_k12$Cluster %in% c("1","6","8","11","12","10")  ,]

create_static_sankey_precise <- function(cluster_subset,
                                         save_path = "E:/human multiome/pictures/new/cellchat/sankey_static.pdf") {

  # Keep the selected clusters in manuscript order.
  target_clusters <- c(10, 8, 12, 6, 11, 1)

  sankey_data <- cluster_subset %>%
    filter(Cluster %in% target_clusters) %>%
    group_by(Cluster, pathway_name) %>%
    summarise(Value = n(), .groups = 'drop') %>%
    filter(!is.na(pathway_name) & pathway_name != "") %>%
    mutate(
      Cluster = factor(paste0("Cluster ", Cluster),
                       levels = paste0("Cluster ", target_clusters)),
      pathway_name = as.character(pathway_name)
    )

  low_saturation_colors <- c(
    "#cd0bbc","#df536b", "#f7d54c","#61d04f", "#2297e6", "#23e1e4"
  )

  cat("包含的Cluster:\n")
  print(unique(sankey_data$Cluster))
  cat("数据行数:", nrow(sankey_data), "\n")

  # Draw the flows first so that the strata cover their ends.
  p <- ggplot(sankey_data,
              aes(axis1 = Cluster, axis2 = pathway_name, y = Value)) +
    geom_alluvium(aes(fill = Cluster), alpha = 0.6, width = 1/12) +
    geom_stratum(fill = "grey80", width = 1/6, alpha = 1, color = "grey50") +
    geom_text(stat = "stratum",
              aes(label = after_stat(stratum)),
              size = 3.5,
              angle = 0,
              hjust = 0.5,
              color = "black",
              fontface = "bold") +
    scale_fill_manual(values = setNames(
      low_saturation_colors[1:length(unique(sankey_data$Cluster))],
      levels(sankey_data$Cluster)
    )) +
    scale_x_discrete(limits = c("Cluster", "Pathway"),
                     expand = c(0.05, 0.05)) +
    labs(title = "Cluster - Pathway 桑基图",
         subtitle = "显示各Cluster到Pathway的LR对分布",
         y = "LR对数量") +
    theme_minimal() +
    theme(legend.position = "none",
          axis.text.x = element_text(face = "bold", size = 12),
          plot.title = element_text(hjust = 0.5, face = "bold", size = 14),
          plot.subtitle = element_text(hjust = 0.5, size = 10))

  ggsave(save_path, p, width = 7, height = 9)

  cat("静态桑基图已保存到:", save_path, "\n")

  return(p)
}

static_sankey <- create_static_sankey_precise(cluster_subset)
