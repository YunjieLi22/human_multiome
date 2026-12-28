# Combine the four age groups and consolidate age metadata.
merge_ages <- function(objects) {
  expected <- c("pcw11", "pcw14", "pcw16", "pcw17")
  if (!setequal(names(objects), expected)) stop("Supply the four named age objects.")
  obj <- integrate_wnn(objects[expected], across_ages = TRUE)
  age <- as.character(obj$age)
  age[age %in% c("pcw16", "pcw17")] <- "pcw16_17"
  obj$new_age <- age
  obj
}

# A complete reviewed label vector can replace the missing maintype_new metadata.
# Use the original maintype labels as a baseline only after reviewing them.
finalize_types <- function(obj, baseline = "maintype_new", overrides = NULL) {
  if (!baseline %in% names(obj[[]])) stop("Missing baseline field: ", baseline)
  labels <- as.character(obj[[]][[baseline]])
  if (!is.null(overrides)) {
    if (is.null(names(overrides))) stop("Name each override by cell ID.")
    check_ids(names(overrides), obj)
    labels[match(names(overrides), colnames(obj))] <- as.character(overrides)
  }
  if (anyNA(labels) || !all(labels %in% type_map$maintype)) {
    stop("Review missing or unknown labels before finalizing.")
  }
  obj$maintype_final <- labels
  Idents(obj) <- "maintype_final"
  obj
}
