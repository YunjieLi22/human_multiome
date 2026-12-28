row_z <- function(x) {
  z <- t(scale(t(x)))
  z[rowSums(!is.finite(z)) == 0, , drop = FALSE]
}

order_peaks <- function(cpm, peak_type) {
  z <- row_z(log2(cpm + 1))
  if (!nrow(z)) stop("No variable cCREs retained.")
  group <- colnames(z)[max.col(z, ties.method = "first")]
  type <- unname(peak_type[rownames(z)])
  type[is.na(type)] <- "Unknown"
  idx <- order(match(group, colnames(z)), match(type, c("Promoter", "Distal", "Exonic", "Intronic", "Unknown")))
  list(z = z[idx, , drop = FALSE],
       annotation = data.frame(peak_id = rownames(z)[idx], dominant = group[idx], peakType = type[idx]))
}

select_ccres <- function() {
  bulk <- readRDS(file.path(out, "pseudobulk.rds"))
  keep <- rowSums(bulk$support >= 4) > 0
  filtered <- bulk$cpm[keep, , drop = FALSE]
  if (!nrow(filtered)) stop("No cCREs passed the sample support filter.")
  saveRDS(filtered, file.path(out, "filtered_cpm.rds"))
  all <- order_peaks(filtered, bulk$peak_type)
  saveRDS(all, file.path(out, "all_ccres.rds"))
  write.csv(all$annotation, file.path(out, "all_ccres.csv"), row.names = FALSE)
  write.csv(data.frame(group = groups, valid = bulk$valid, supported = colSums(bulk$support >= 4)),
            file.path(out, "support.csv"), row.names = FALSE)
}
