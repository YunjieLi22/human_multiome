# Steps 1 and 2 | Transfer subtype labels, then extract Seurat subsets.
# Call these functions in order with the original objects in memory:
# all_combine <- annotate_cells(all_combine, dchc_all, reh_metadata, mesen_metadata,
#                               endo_fina, glial_fina, immunocyte_fina)
# snRNA <- transfer_to_snRNA(all_combine, snRNA)
# sv_input <- extract_niche(snRNA, "SV")
# lr_input <- extract_lr(snRNA)

# 1. Match cell IDs, using age and barcode when prefixes differ ----
match_cells <- function(target, reference) {
  key <- function(x) {
    if (anyNA(x$new_age)) stop("Missing new_age values.")
    paste(x$new_age, sub(".*#", "", colnames(x)), sep = ":")
  }
  to <- key(target)
  from <- key(reference)
  pos <- match(colnames(target), colnames(reference))
  if (any(to != from[pos], na.rm = TRUE)) stop("Age mismatch for matching cell IDs.")

  # Never assign one barcode to several cells within the same age.
  fallback <- is.na(pos) & to %in% from
  ambiguous <- union(from[duplicated(from)], to[duplicated(to)])
  if (any(to[fallback] %in% ambiguous)) stop("Ambiguous age/barcode. Check cell IDs.")
  pos[fallback] <- match(to[fallback], from)
  pos
}

# Apply subtype labels in the original order, starting with the broad cell type.
annotate_cells <- function(all_combine, dchc_all, reh_metadata, mesen_metadata,
                           endo_fina, glial_fina, immunocyte_fina) {
  domain <- c(IPhC_IBC = "IPhC_IBC_domain", IPC = "IPhC_IBC_domain",
              OPC = "PC_DC_domain", DC = "PC_DC_domain",
              intermediate_IHC = "IHC_domain", IHC = "IHC_domain",
              intermediate_OHC = "OHC_domain", OHC = "OHC_domain")
  types <- as.character(dchc_all$newtype_final)
  idx <- types %in% names(domain)
  types[idx] <- domain[types[idx]]
  dchc_all$cellchat_type <- types

  ids <- colnames(all_combine)
  labels <- setNames(as.character(all_combine$maintype_final), ids)
  tables <- list(reh_metadata, dchc_all[[]], mesen_metadata)
  fields <- c("subtype_merge", "cellchat_type", "subtype_use")
  for (i in seq_along(tables)) {
    cells <- intersect(ids, rownames(tables[[i]]))
    if (!length(cells)) stop("No shared cell IDs for ", fields[i])
    pos <- match(cells, rownames(tables[[i]]))
    labels[cells] <- as.character(tables[[i]][[fields[i]]][pos])
  }

  for (obj in list(endo_fina, glial_fina, immunocyte_fina)) {
    pos <- match_cells(all_combine, obj)
    hit <- !is.na(pos)
    if (!any(hit)) stop("No matching cells in a merge_type annotation object.")
    labels[hit] <- as.character(obj$merge_type[pos[hit]])
  }
  if (anyNA(labels) || any(!nzchar(labels))) stop("Incomplete cellchat_type labels.")
  all_combine$cellchat_type <- labels
  all_combine
}

# Copy the completed labels to an existing snRNA object without replacing its RNA data.
transfer_to_snRNA <- function(all_combine, snRNA) {
  pos <- match_cells(snRNA, all_combine)
  if (anyNA(pos)) stop(sum(is.na(pos)), " snRNA cells lack a match in all_combine.")
  labels <- as.character(all_combine$cellchat_type[pos])
  if (length(labels) != ncol(snRNA) || anyNA(labels) || any(!nzchar(labels))) {
    stop("Run annotate_cells() and check the labels in all_combine.")
  }
  snRNA$cellchat_type <- setNames(labels, colnames(snRNA))
  snRNA
}

# 2. Define the niches and extract both ages ----
# Fibroblast IDs 0-8 correspond to SERPINE2, CA10, PDZRN4, INPP4B, NRG1,
# GPM6A, FOXD1, NDST4 and GPC3, respectively.
fib <- function(id) paste0("Mesenchymal_", id)
ages <- c(PCW11 = "pcw10_11", PCW16 = "pcw16_17")
endo <- paste0("Endothelial_", c(0, 1, 2, 4))
immune <- paste0("Immunocyte_", 1:4)
floor_fib <- fib(c(0, 1, 3))
floor_epi <- c("PC_DC_domain", "IPhC_IBC_domain", "IHC_domain", "OHC_domain",
               "Lateral_Pro", "Medial_Pro", "OSC/HeC", "KOC", "ISC/IDC")
progenitors <- c("FPC", "Mitotic FPC")
sv_cells <- c("MPC", "MC", "RC", "Mitotic RPC")
roof_cells <- c("RMC1", "RMC2", "RPC", "Mitotic RPC")
sgn_fib <- fib(c(0, 1, 3, 4, 8))

# Broad niches for Figure 6A-D and the epithelial analysis.
niches <- list(
  SV    = c(endo, immune[1:3], floor_fib, fib(7), sv_cells, "Melanocyte"),
  RMC   = c(immune[1:3], fib(5), roof_cells),
  Floor = c(endo, immune[1:3], floor_fib, floor_epi, "RC", progenitors),
  SGN   = c(endo, immune, paste0("Glial_", 1:4), sgn_fib, "Neuron"),
  Epi   = c(floor_fib, floor_epi, progenitors)
)

# Each subtype selection has its own name and output file.
subsets <- list(
  M0_floor = c(fib(0), floor_epi, progenitors),
  M1_floor = c(fib(1), floor_epi, progenitors),
  M3_floor = c(fib(3), floor_epi, progenitors),
  M0_sv = c(fib(0), sv_cells),
  M1_sv = c(fib(1), sv_cells),
  M3_sv = c(fib(3), sv_cells),
  M7_sv = c(fib(7), sv_cells),
  M5_rmc = c(fib(5), roof_cells),
  M0_1_3_4_8_sgn = c(sgn_fib, "Neuron"),
  Epi_receivers = c(floor_epi, progenitors)
)

check_labels <- function(obj) {
  labels <- obj$cellchat_type
  if (length(labels) != ncol(obj) || anyNA(labels) || any(!nzchar(as.character(labels)))) {
    stop("Transfer the subtype labels before extracting niches.")
  }
}

# Return both ages. Supply a directory to save the subsets as well.
extract_niche <- function(snRNA, niche, out = NULL) {
  check_labels(snRNA)
  groups <- c(niches, subsets)[[niche]]
  if (is.null(groups)) stop("Unknown niche: ", niche)
  pair <- lapply(ages, function(age) {
    keep <- snRNA$new_age %in% age & snRNA$cellchat_type %in% groups
    if (!any(keep)) stop("No cells for ", niche, " at ", age)
    obj <- subset(snRNA, cells = colnames(snRNA)[keep])
    obj$samples <- obj$new_age
    obj
  })
  attr(pair, "niche") <- niche
  if (!is.null(out)) {
    dir.create(out, recursive = TRUE, showWarnings = FALSE)
    if (niche %in% names(niches)) {
      tag <- if (niche == "Floor") "down" else tolower(niche)
      for (id in names(pair)) {
        file <- sprintf("%s_%s.rds", tolower(id), tag)
        saveRDS(pair[[id]], file.path(out, file))
      }
    } else {
      PCW11 <- pair$PCW11
      PCW16 <- pair$PCW16
      save(PCW11, PCW16, file = file.path(out, paste0(niche, ".RData")))
    }
  }
  pair
}

# 2b. Prepare the pooled or age-specific LR inputs in matrix column order ----
floor_targets <- c("Medial_Pro", "IPhC_IBC_domain", "IHC_domain", "Lateral_Pro",
                   "PC_DC_domain", "OHC_domain", "ISC/IDC", "KOC", "OSC/HeC")
routes <- list(
  Floor = list(from = floor_fib, to = floor_targets),
  RMC   = list(from = fib(5), to = c("RMC1", "RMC2")),
  SV    = list(from = fib(7), to = c("RC", "MPC", "MC")),
  SGN   = list(from = fib(c(4, 8)), to = "Neuron")
)

extract_lr <- function(snRNA, age = NULL) {
  check_labels(snRNA)
  selected <- routes
  tag <- "pooled"
  if (!is.null(age)) {
    tag <- match.arg(age, names(ages))
    snRNA <- extract_niche(snRNA, "Epi")[[tag]]
    selected <- routes["Floor"]
    targets <- c(floor_targets, progenitors)
    if (tag == "PCW11") targets <- setdiff(targets, c("IHC_domain", "OHC_domain"))
    selected$Floor$to <- targets
  }
  receivers <- unique(unlist(lapply(selected, "[[", "to"), use.names = FALSE))
  senders <- unique(unlist(lapply(selected, "[[", "from"), use.names = FALSE))
  pick <- function(groups) subset(snRNA, cells = colnames(snRNA)[snRNA$cellchat_type %in% groups])
  receiver <- if (is.null(age)) pick(receivers) else pick(c(floor_epi, progenitors))
  obj <- if (is.null(age)) pick(c(senders, receivers)) else snRNA
  obj$samples <- obj$new_age
  list(obj = obj, receiver = receiver, routes = selected, tag = tag)
}
