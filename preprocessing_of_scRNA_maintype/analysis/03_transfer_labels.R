# Transfer age-matched multiome annotations using the original reference fields.
map_age <- function(query, reference, age) {
  stopifnot(age %in% c("pcw11", "pcw14", "pcw16"))
  field <- if (age == "pcw11") "maintype" else "maintype_new"
  dims <- if (age == "pcw11") 1:30 else 1:50
  if (!field %in% names(reference[[]])) stop("Missing reference field: ", field)
  if (age == "pcw16") query$batch <- query$orig.ident
  if (age != "pcw11") query <- JoinLayers(query, assay = "RNA")
  anchors <- FindTransferAnchors(
    reference = reference, query = query, normalization.method = "LogNormalize",
    reference.reduction = "pca", dims = dims
  )
  query <- MapQuery(
    anchorset = anchors, query = query, reference = reference,
    refdata = list(cluster = field), reference.reduction = "pca"
  )
  query$maintype <- query$predicted.cluster
  query
}
