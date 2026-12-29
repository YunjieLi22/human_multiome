# Hearing-associated variants | Coordinate allele normalization and chromosome-wise overlap analysis.
code_root <- Sys.getenv("GWAS_CODE_ROOT")
if (!nzchar(code_root)) stop("Set GWAS_CODE_ROOT")

for (file in c("00_config","01_prepare_variants","02_prepare_regulatory_regions","03_overlap_analysis",
               "04_integrate_evidence","05_celltype_annotation","06_candidate_ranking","08_validation")) {
  source(file.path(code_root,paste0(file,".R")),local=FALSE)
}
mode <- Sys.getenv("GDC_MODE","full")
message_stage(paste("Run mode",mode))
validate_small_cases()
input_signature <- function(paths) {
  f <- file.info(paths)
  if(any(is.na(f$size))) stop("Missing input(s): ",paste(paths[is.na(f$size)],collapse=", "))
  paste(paths,f$size,as.numeric(f$mtime))
}
script_signature <- function(files) unname(tools::md5sum(file.path(code_root,files)))
cache_stage <- function(path, signature, maker) {
  if(file.exists(path)) {
    cached <- readRDS(path)
    if(identical(cached$signature,signature)) return(cached$value)
  }
  value <- maker()
  save_stage(list(signature=signature,value=value),path)
  value
}
dv_signature <- c(input_signature(c(file.path(data_dir,"dvpred.tsv"),chain_file)),
                  script_signature(c("00_config.R","01_prepare_variants.R")))
library_info <- capture.output(sessionInfo())
writeLines(library_info,p("01_data_qc","R_sessionInfo.txt"))
message_stage("Checking input tables")
geo <- cache_stage(p("tmp","regulatory.rds"),
  c(input_signature(c(file.path(data_dir,c("Epithelial_P2G.xlsx","Epithelial cell type-specific cCERs and genes.xlsx")),
        file.path(scenic_dir,c("eRegulon_direct.tsv","eRegulons_extended.tsv","SCENICplus_heatmap_data.xlsx")))),
    script_signature(c("00_config.R","02_prepare_regulatory_regions.R"))),prepare_regions)
stopifnot(all(c("scenicplus_direct","scenicplus_extended","p2g","celltype_ccre") %chin% geo$regions$source))
message_stage("Processing DVPred coordinates")
dv <- cache_stage(p("tmp","dvpred.rds"),dv_signature,read_dvpred)
stopifnot(dv[map_status=="ok",.N]>0L)
if(mode=="preflight") {
  message_stage(sprintf("Preflight complete, %s DVPred keys mapped to hg38",dv[map_status=="ok",.N]))
  quit(save="no")
}
dv_lookup <- collapse_dvpred_mappings(dv)
shard_manifest <- c(p("tmp","gdc_shards","complete"), p("tmp","gdc_shards","read_counts.tsv"))
order_names <- c(sub("^chr","",chromosomes),"other")
catalog <- function(folder) {
  x <- list.files(folder,pattern="^gdc_.*\\.tsv$",full.names=TRUE)
  names(x) <- sub("^gdc_(.*)\\.tsv$","\\1",basename(x))
  x[intersect(order_names,names(x))]
}
shard_fingerprint <- function(file) {
  f <- file.info(file)
  if(is.na(f$size)) stop("Could not access GDC projection: ",file)
  c(as.character(f$size),as.character(as.numeric(f$mtime)))
}
signature <- c(dv_signature,input_signature(c(file.path(data_dir,"gdc_variant.gz"),p("tmp","regulatory.rds"))),
  script_signature(c("03_overlap_analysis.R","04_integrate_evidence.R","05_celltype_annotation.R","run_all.R")))
process_chr <- function(name, shard) {
  final_shard <- p("tmp","gdc_shards",basename(shard))
  if(!file.exists(shard) && file.exists(final_shard)) shard <- final_shard
  shard_data_signature <- shard_fingerprint(shard)
  # Cache reuse depends on both upstream inputs and the chromosome projection.
  fingerprint <- c(signature,shard_data_signature)
  shard_name <- p("tmp",paste0("overlap_",name,".rds"))
  fragment <- p("tmp",paste0("variant_projection_",name,".tsv.gz"))
  if(file.exists(shard_name)){
    previous <- readRDS(shard_name)
    if(identical(previous$signature,fingerprint) &&
       (is.null(previous$fragment) || file.exists(previous$fragment))) return(shard_name)
  }
  message_stage(paste("Chromosome",name))
  ch <- paste0("chr",name)
  d <- dv_lookup[startsWith(variant_key,paste0(ch,":"))]
  v <- prepare_gdc_chromosome(shard,d)
  if(!file.exists(shard) && file.exists(final_shard)) shard <- final_shard
  if(!identical(shard_fingerprint(shard),shard_data_signature)) stop("Projection changed during read: ",name)
  total <- nrow(v$all)
  if(total) {
    temp <- tempfile(".variant-",tmpdir=p("tmp"))
    on.exit(unlink(temp),add=TRUE)
    fwrite(v$all,temp,col.names=FALSE,sep="\t",quote=FALSE,na="",compress="gzip",nThread=1L)
    if(!file.rename(temp,fragment)) stop("Fragment rename failed")
    field_names <- names(v$all)
    shared_keys <- v$all[!is.na(dvpred_hg19_keys),variant_key]
    dv_counts <- v$all[, .N, by=dvpred_status]
    hit <- overlap_chromosome(v$all,geo,ch)
    sh <- unique(c(hit$witnesses$variant_key,hit$edge$variant_key))
    focus <- v$all[variant_key %chin% sh]
    links <- integrate_links(hit$hits)
    typed <- annotate_subtypes(hit$hits,links,geo)
  } else {
    fragment <- NULL
    field_names <- NULL
    shared_keys <- character()
    dv_counts <- data.table()
    hit <- list(hits=data.table(),edge=data.table(),witnesses=data.table())
    focus <- links <- typed <- data.table()
  }
  output <- list(signature=fingerprint,total=total,fragment=fragment,field_names=field_names,
     shared=shared_keys,dv_counts=dv_counts,qc=v$qc,rejected=v$rejected,
     focus=focus,detail=hit$hits,witnesses=hit$witnesses,boundary=hit$edge,links=links,typed=typed)
  save_stage(output,shard_name)
  message_stage(sprintf("Chromosome %s finished, %s normalized variants, %s source hits",name,total,nrow(hit$hits)))
  shard_name
}
message_stage("Normalizing alleles and computing overlaps by chromosome")
staging <- Sys.getenv("GDC_STAGING")
if(!nzchar(staging)) {
  # The compressed disease-evidence tables have a different set of fields.
  prep <- c(file.path(code_root, "prepare_gdc_shards.sh"),
            file.path(data_dir, "gdc_variant.gz"), p("tmp"))
  if(system2("bash", shQuote(prep)) != 0L) stop("GDC overlap shard preparation failed")
} else {
  stopifnot(dirname(staging)==p("tmp"),grepl("^gdc_shards\\.[A-Za-z0-9]+$",basename(staging)))
  seen <- character()
  started <- Sys.time()
  repeat {
    if(all(file.exists(shard_manifest))) break
    if(difftime(Sys.time(),started,units="mins")>90) stop("GDC projection did not finish")
    growing <- catalog(staging)
    if(length(growing)) {
      info <- file.info(growing)
      ready <- growing[seq_along(growing)<length(growing) & 
                        !is.na(info$mtime) & as.numeric(difftime(Sys.time(),info$mtime,units="secs"))>45 &
                        !names(growing) %chin% seen]
      if(length(ready)) {
        partial <- parallel::mclapply(names(ready),function(name) process_chr(name,ready[[name]]),
                                      mc.cores=4L,mc.preschedule=FALSE)
        good <- !vapply(partial,inherits,logical(1),"try-error") & !vapply(partial,is.null,logical(1))
        seen <- c(seen,names(ready)[good])
      }
    }
    if(!all(file.exists(shard_manifest))) Sys.sleep(15)
  }
}
stopifnot(all(file.exists(shard_manifest)))
detected_shards <- catalog(p("tmp","gdc_shards"))
stopifnot(length(detected_shards)>0L)
paths <- parallel::mclapply(names(detected_shards),function(name) process_chr(name,detected_shards[[name]]),
                           mc.cores=workers,mc.preschedule=FALSE)
names(paths) <- names(detected_shards)
check_workers(paths)
parts <- lapply(paths,readRDS)
total <- sum(vapply(parts,function(z) z$total,numeric(1L)))
bind <- function(f) rbindlist(lapply(parts,function(z) z[[f]]),use.names=TRUE,fill=TRUE)
fragments <- Filter(Negate(is.null),lapply(parts,function(z) z$fragment))
header_names <- Filter(Negate(is.null),lapply(parts,function(z) z$field_names))
stopifnot(length(fragments)>0L,all(vapply(header_names,identical,logical(1L),header_names[[1L]])))
header_file <- p("tmp","variant_header.gz")
h <- gzfile(header_file,"wt")
writeLines(paste(header_names[[1L]],collapse="\t"),h)
close(h)
outfile <- p("02_variant_annotation","variants_grch38.tsv.gz")
pending <- tempfile(".variants-",tmpdir=dirname(outfile))
status <- system2("cat",shQuote(c(header_file,unlist(fragments,use.names=FALSE))),stdout=pending)
if(status!=0L || !file.rename(pending,outfile)) stop("Could not assemble projected GDC table")
rejected <- bind("rejected")
qc <- bind("qc")
write_table(qc[,.(records=sum(n)),by=status],p("01_data_qc","variant_normalization.tsv"))
write_table(rejected,p("01_data_qc","variant_exclusions.tsv.gz"))
read_counts <- fread(shard_manifest[2],header=FALSE,col.names=c("metric","records"))
write_table(read_counts,p("01_data_qc","gdc_read_counts.tsv"))
write_table(bind("dv_counts")[,.(N=sum(N)),by=dvpred_status],p("02_variant_annotation","dvpred_score_status.tsv"))
shared <- unique(unlist(lapply(parts,function(z) z$shared),use.names=FALSE))
dv[, coverage_status := fcase(map_status!="ok","unresolved",variant_key %chin% shared,"shared",default="DVPred_only_mapped")]
coverage <- data.table(named_count=c("GDC_unique_GRCh38","DVPred_input_unique_hg19","mapped_DVPred_GRCh38",
      "shared_normalized_keys","DVPred_only_mapped_keys","GDC_only_among_mappable_DVPred","DVPred_unresolved_hg19"),
  value=c(total,nrow(dv),nrow(dv_lookup),length(shared),nrow(dv_lookup)-length(shared),
          total-length(shared),dv[map_status!="ok",.N]))
write_table(coverage,p("02_variant_annotation","dvpred_coverage.tsv"))
write_table(dv,p("02_variant_annotation","dvpred_liftover_and_coverage.tsv.gz"))
detail <- bind("detail")
witnesses <- bind("witnesses")
boundary <- bind("boundary")
links <- bind("links")
cells <- bind("typed")
selected <- bind("focus")
stopifnot(nrow(witnesses)>0L,nrow(links)>0L)
message_stage("Publishing overlaps, subtype evidence and ranks")
for (method in c("scenicplus_direct","scenicplus_extended","p2g","celltype_ccre")) {
  write_table(detail[source==method],p("03_overlap",paste0(method,".tsv.gz")))
}
write_table(boundary,p("03_overlap","boundary_sensitive.tsv.gz"))
variants <- summarize_variants(selected,witnesses,links,cells)
priority <- rank_candidates(links,cells,variants)
write_table(variants,p("04_integrated","variant_summary.tsv.gz"))
write_table(links,p("04_integrated","regulatory_links.tsv.gz"))
write_table(cells,p("04_integrated","celltype_evidence.tsv.gz"))
write_table(priority,p("04_integrated","priority_candidates.tsv.gz"))
checks <- validate_outputs(variants,witnesses,links,cells,priority,detail,boundary,coverage)
message_stage("ANALYSIS TABLES WRITTEN")
