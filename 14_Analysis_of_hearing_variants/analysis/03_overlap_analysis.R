# Hearing-associated variants | Find variant and regulatory interval intersections with genomic ranges.

candidate_overlaps <- function(variants, regions) {
  if (!nrow(variants) || !nrow(regions)) return(data.table())
  vr <- gr(variants$chr,variants$span_start,variants$span_end)
  # Evaluate each allele span against both interval definitions on either strand.
  primary <- findOverlaps(vr,gr(regions$chr,regions$start1,regions$end1),ignore.strand=TRUE)
  alternate <- findOverlaps(vr,gr(regions$chr,regions$start2,regions$end2),ignore.strand=TRUE)
  a <- data.table(v=queryHits(primary),r=subjectHits(primary),primary_hit=TRUE)
  b <- data.table(v=queryHits(alternate),r=subjectHits(alternate),alternate_hit=TRUE)
  hits <- merge(a,b,by=c("v","r"),all=TRUE,sort=FALSE)
  if (!nrow(hits)) return(data.table())
  z <- cbind(variants[hits$v,.(variant_key,pos,ref,alt,span_start,span_end,variant_type)],
             regions[hits$r])
  z[, primary_hit := hits$primary_hit %in% TRUE]
  z[, alternate_hit := hits$alternate_hit %in% TRUE]
  z[, boundary_sensitive := !(primary_hit & alternate_hit)]
  z
}

overlap_chromosome <- function(variants, inputs, chromosome) {
  hits <- candidate_overlaps(variants, inputs$grid[chr==chromosome])
  if (!nrow(hits)) return(list(hits=data.table(), edge=data.table(), witnesses=data.table()))
  boundary <- hits[boundary_sensitive==TRUE]
  raw <- hits[boundary_sensitive==FALSE]
  if (!nrow(raw)) return(list(hits=data.table(), edge=boundary, witnesses=raw))
  provenance <- inputs$regions[chr==chromosome, !c("source","chr","region","raw_region","start1","end1","start2","end2")]
  detail <- merge(raw, provenance, by="region_source", allow.cartesian=TRUE,sort=FALSE)
  list(hits=detail,edge=boundary,witnesses=raw)
}
