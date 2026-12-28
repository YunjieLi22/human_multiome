# Step 3 | Fit CellChat models using the subsets prepared in extract_niches.R.
# Example: sv <- analyze_niche(sv_input, out = "results")
#          pooled <- analyze_lr(lr_input, out = "results")

# Fit one network or a pair of age-specific networks ----
run_cellchat <- function(obj) {
  meta <- obj[[]][, "cellchat_type", drop = FALSE]
  meta$samples <- obj$new_age
  old_options <- options(future.globals.maxSize = 1024 * 1024^2)
  on.exit(options(old_options), add = TRUE)
  previous <- future::plan("sequential")
  on.exit(future::plan(previous), add = TRUE)

  cc <- createCellChat(obj, meta = meta, group.by = "cellchat_type")
  cc@DB <- CellChatDB.human
  cc <- subsetData(cc)
  cc <- identifyOverExpressedGenes(cc)
  cc <- identifyOverExpressedInteractions(cc)
  cc <- smoothData(cc, adj = PPI.human)
  cc <- computeCommunProb(cc, type = "triMean", raw.use = FALSE)
  cc <- computeCommunProbPathway(cc)
  cc <- aggregateNet(cc)
  netAnalysis_computeCentrality(cc, slot.name = "netP")
}

analyze_niche <- function(inputs, out = NULL) {
  niche <- attr(inputs, "niche")
  if (is.null(niche) || !identical(names(inputs), c("PCW11", "PCW16"))) {
    stop("Pass the pair returned by extract_niche().")
  }
  pair <- lapply(inputs, run_cellchat)
  if (!is.null(out)) {
    dir.create(out, recursive = TRUE, showWarnings = FALSE)
    saveRDS(pair, file.path(out, paste0(niche, "_networks.rds")))
    for (id in names(pair)) {
      file <- sprintf("%s_%s_communication.csv", tolower(id), tolower(niche))
      write.csv(subsetCommunication(pair[[id]]), file.path(out, file), row.names = FALSE)
    }
  }
  pair
}

# A complex qualifies if at least one subunit is a marker of its receiver.
match_receptors <- function(net, markers, routes) {
  markers <- subset(markers, p_val_adj < 0.05 & avg_log2FC > 0.58)
  genes <- split(as.character(markers$gene), markers$cluster)
  net[] <- lapply(net, function(x) if (is.factor(x)) as.character(x) else x)
  blocks <- lapply(routes, function(r) {
    d <- net[net$source %in% r$from & net$target %in% r$to, , drop = FALSE]
    d <- d[order(d$target, -d$prob), , drop = FALSE]
    d$matched_gene <- vapply(seq_len(nrow(d)), function(i) {
      parts <- strsplit(d$receptor[i], "_", fixed = TRUE)[[1]]
      paste(intersect(parts, genes[[d$target[i]]]), collapse = ", ")
    }, character(1))
    d[nzchar(d$matched_gene), , drop = FALSE]
  })
  d <- do.call(rbind, unname(blocks))
  if (!nrow(d)) stop("No interactions matched the receiver markers.")
  d$unit <- paste(d$source, d$target, sep = "-")
  d$interaction <- paste(d$ligand, d$receptor, sep = "|")
  d
}

# Build aligned expression and probability matrices ----
lr_matrices <- function(d, rna, groups, routes) {
  units <- unlist(lapply(routes, function(r) {
    lapply(r$from, function(s) paste(s, r$to, sep = "-"))
  }), use.names = FALSE)
  pairs <- unique(d$interaction)
  expr <- prob <- matrix(0, length(pairs), length(units), dimnames = list(pairs, units))
  cells <- split(seq_along(groups), groups)

  score <- function(name, group, ligand = FALSE) {
    # Metabolite labels encode the contributing genes after the prefix.
    parts <- strsplit(name, "_", fixed = TRUE)[[1]]
    if (ligand && grepl("^(Cholesterol|DHEAS|RA|Glu)-", name)) {
      parts <- strsplit(name, "-", fixed = TRUE)[[1]][2]
      if (startsWith(name, "Glu-")) parts <- strsplit(parts, "_", fixed = TRUE)[[1]]
    }
    values <- vapply(parts, function(gene) {
      if (!gene %in% rownames(rna)) return(0)
      mean(rna[gene, cells[[group]]], na.rm = TRUE)
    }, numeric(1))
    values[is.na(values)] <- 0
    if (ligand && startsWith(name, "Glu-")) min(values) else mean(values)
  }

  if (anyDuplicated(d[c("interaction", "unit")])) stop("Duplicate LR pair within a route.")
  for (i in seq_len(nrow(d))) {
    p <- d$interaction[i]
    u <- d$unit[i]
    expr[p, u] <- score(d$ligand[i], d$source[i], TRUE) * score(d$receptor[i], d$target[i])
    prob[p, u] <- d$prob[i]
  }
  keep <- apply(expr, 1, max) >= 0.01 & apply(prob, 1, max) >= 0.01
  list(expr = expr, prob = prob, keep = keep)
}

# Cluster nonzero LR rows before the S9B display filter ----
cluster_lr <- function(m, d, k = 12) {
  x <- scale(m$expr[rowSums(m$expr) > 0, , drop = FALSE])
  x <- x[, apply(x, 2, function(v) all(is.finite(v))), drop = FALSE]
  if (nrow(x) <= k || ncol(x) < 2) stop("Insufficient LR pairs or variable columns.")
  pc <- prcomp(x, center = FALSE, scale. = FALSE)$x
  set.seed(123)
  fit <- kmeans(pc[, seq_len(min(50, ncol(pc))), drop = FALSE],
                centers = k, nstart = 25, iter.max = 100)

  tab <- data.frame(Cluster = unname(fit$cluster), LR_Pair = rownames(x))
  tab <- tab[order(tab$Cluster, tab$LR_Pair), ]
  idx <- match(tab$LR_Pair, d$interaction)
  tab$Ligand <- d$ligand[idx]
  tab$Receptor <- d$receptor[idx]
  tab$pathway_name <- d$pathway_name[idx]

  average <- function(z) {
    out <- rowsum(z[tab$LR_Pair, , drop = FALSE], tab$Cluster) / as.numeric(table(tab$Cluster))
    rownames(out) <- paste0("Cluster_", rownames(out))
    out
  }
  list(table = tab, expression_cluster_means = average(m$expr),
       prob_cluster_means = average(m$prob))
}

# Analyze the prepared pooled or age-specific LR inputs ----
analyze_lr <- function(inputs, k = NULL, out = NULL) {
  if (!all(c("obj", "receiver", "routes", "tag") %in% names(inputs))) {
    stop("Pass the result of extract_lr().")
  }
  tag <- inputs$tag
  if (is.null(k)) k <- if (tag == "pooled") 12 else 8
  receiver <- inputs$receiver
  if (tag == "pooled") Idents(receiver) <- "cellchat_type"
  markers <- FindAllMarkers(receiver, only.pos = TRUE, min.pct = 0.25, logfc.threshold = 0.5)

  obj <- inputs$obj
  Idents(obj) <- "cellchat_type"
  cellchat <- run_cellchat(obj)
  df.net <- subsetCommunication(cellchat)
  d <- match_receptors(df.net, markers, inputs$routes)
  rna <- GetAssayData(obj)
  groups <- obj$cellchat_type[match(colnames(rna), colnames(obj))]
  if (anyNA(groups)) stop("Check RNA cell names and cellchat_type.")
  m <- lr_matrices(d, rna, groups, inputs$routes)
  clusters <- cluster_lr(m, d, k)

  if (!is.null(out)) {
    dir.create(out, recursive = TRUE, showWarnings = FALSE)
    prefix <- file.path(out, paste0(tag, "_"))
    save(cellchat, df.net, file = paste0(prefix, "cellchat.RData"))
    write.csv(markers, paste0(prefix, "receiver_markers.csv"), row.names = FALSE)
    write.csv(d, paste0(prefix, "LRpairs.csv"), row.names = FALSE)
    write.csv(clusters$table, paste0(prefix, "cluster_table_k", k, ".csv"), row.names = FALSE)
    saveRDS(list(matrices = m, clusters = clusters), paste0(prefix, "lr_k", k, ".rds"))
  }
  list(cellchat = cellchat, df.net = df.net, df_final = d, matrices = m, clusters = clusters,
       expression_final = m$expr[m$keep, , drop = FALSE],
       prob_final = m$prob[m$keep, , drop = FALSE])
}

# Original cell colors for the scatter and chord plots ----
celltype_colors <- c(
  Neuron = "#50bdd1", Lateral_Pro = "#03C7D7", PC_DC_domain = "#c4b0d5",
  IPhC_IBC_domain = "#e377c3", Medial_Pro = "#9F695E", IHC_domain = "#F49F4B",
  OHC_domain = "#00B793", RMC1 = "#ff9896", RMC2 = "#c49c94", RPC = "#99df8a",
  "Mitotic RPC" = "#28a3ff", MPC = "#15becf", MC = "#afc7e8", SDC = "#c4b0d5",
  "Mitotic FPC" = "#1f76b3", FPC = "#ff7f0f", "ISC/IDC" = "#d72929", KOC = "#ab40fc",
  MSDC = "#e377c3", RC = "#b6bd61", "OSC/HeC" = "#ffbb78", HC = "#289e67",
  setNames(c("#A4C7D9", "#A30059", "#063FAC", "#71C33A", "#63FFAC",
             "#E14AEC", "#8FB0FF", "#7F7F7F", "#FFFF00"), paste0("Mesenchymal_", 0:8)),
  setNames(c("#301C50", "#F1FFE2", "#ED96BD", "#076291"), paste0("Immunocyte_", 1:4)),
  setNames(c("#FF8C00", "#1CE6FF", "#927D85", "#a7bfc8"), paste0("Glial_", 1:4)),
  setNames(c("#FDE7E4", "#FF136F", "#84A59D", "#4B27A2"), paste0("Endothelial_", c(0, 1, 2, 4)))
)
