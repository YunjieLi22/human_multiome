# Historical cluster IDs are suggestions for marker review only.
suggest_lineage <- function(run, cluster, subtype) {
  maps <- list(
    dc_11 = c("6" = "IHC_pro", "8" = "OHC_pro", "3" = "PC_DC_Pro",
              "4" = "PC_DC", "5" = "PC_DC", "2" = "IPhC_IBC", "1" = "IPhC_IBC_Pro"),
    dc_14 = c("6" = "IPhC_IBC_Pro", "2" = "PC_DC_Pro", "7" = "PC_DC",
              "0" = "PC_DC", "3" = "PC_DC", "5" = "PC_DC", "9" = "PC_DC",
              "1" = "IPhC_IBC", "4" = "IPhC_IBC", "8" = "IPhC_IBC"),
    dc_16 = c("2" = "PC_DC_Pro", "1" = "IPhC_IBC_Pro",
              setNames(rep("PC_DC", 7), c(3, 4, 5, 6, 10, 15, 16)),
              setNames(rep("IPhC_IBC", 7), c(0, 7, 8, 11, 12, 14, 17))),
    hc_14 = c("0" = "OHC", "1" = "OHC", "4" = "OHC", "5" = "IHC",
              "6" = "IHC", "2" = "HC_Pro1", "3" = "HC_Pro2"),
    hc_16 = c("4" = "IHC", "0" = "OHC", "3" = "OHC", "5" = "OHC",
              "6" = "OHC", "2" = "HC_Pro1", "1" = "HC_Pro2")
  )
  if (!run %in% names(maps)) return(rep(NA_character_, length(cluster)))
  ans <- unname(maps[[run]][as.character(cluster)])
  if (run == "dc_14") {
    ans[cluster == "7" & subtype == "MSDC"] <- "IPhC_IBC"
    ans[ans %in% "IPhC_IBC" & subtype == "SDC"] <- "PC_DC"
  }
  ans
}

# These two rules apply after combining the late DC and HC subsets.
late_labels <- function(label, subtype) {
  label[label == "IPhC_IBC" & subtype == "SDC"] <- "PC_DC_Pro"
  label[label %in% c("PC_DC", "PC_DC_Pro") & subtype == "MSDC"] <- "IPhC_IBC_Pro"
  label
}

# Only use historical clusters2 and within-domain IDs from the original annotation.
historical_labels <- function(clusters2, subcluster) {
  lookup <- c("13" = "IHC", "6" = "OHC", "8" = "OHC", new_3 = "intermediate_IHC",
              new_0 = "intermediate_OHC", new_2 = "intermediate_OHC",
              "1" = "Lateral_Pro", "3" = "Lateral_Pro", "4" = "Medial_Pro")
  ans <- unname(lookup[as.character(clusters2)])
  lateral <- clusters2 %in% c("2", "9", "11", "12")
  medial <- clusters2 %in% c("0", "10")
  ans[lateral & subcluster %in% c("0", "3")] <- "DC"
  ans[lateral & subcluster %in% c("1", "2")] <- "OPC"
  ans[medial & subcluster %in% "1"] <- "IPC"
  ans[medial & subcluster %in% c("0", "2", "3", "4")] <- "IPhC_IBC"
  ans
}
