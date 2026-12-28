# Hair cell pseudotime | Integrate expression within each lineage using the selected CCA settings.
suppressPackageStartupMessages({library(Seurat); library(Signac)})
options(Seurat.object.assay.version="v5")
result="01_CCA";parameters=read.csv("00_config/parameters.csv")
picked <- commandArgs(TRUE)
if(length(picked)) parameters <- parameters[parameters$lineage==match.arg(picked,c("IHC","OHC")),]
input <- Sys.getenv("COCHLEA_RDS")
if (!nzchar(input)) stop("Set COCHLEA_RDS to the RNA/ATAC Seurat RDS")
src <- readRDS(input)
rna <- LayerData(src[["RNA"]],layer="counts")
meta <- src[[]][,c("batch","sample","newtype_final","age","orig.ident")]
rm(src)
invisible(gc())
stage_levels <- list(IHC=c("Medial_Pro","intermediate_IHC","IHC"),
                     OHC=c("Lateral_Pro","intermediate_OHC","OHC"))
palette <- c("#332288","#117733","#44AA99","#88CCEE","#004488","#999933",
             "#CC6677","#AA4499","#882255","#DDCC77","#EE7733","#666666")
for (i in seq_len(nrow(parameters))) {
  p <- parameters[i,]
  lineage <- p$lineage
  set.seed(p$seed)
  # Match the locked barcode order before constructing the Seurat object.
  ids=read.csv(file.path("shared_data",lineage,"cell_order.csv"))$cell_barcode
  m <- meta[ids,,drop=FALSE]
  m$lineage <- lineage
  levels <- stage_levels[[lineage]]
  m$newtype_final <- factor(m$newtype_final,levels=levels)
  m$selected_version <- p$selected_version
  stopifnot(!anyNA(m),
            setequal(m$sample,c("v3","v4")),length(unique(m$batch))==length(palette),
            length(ids)==c(IHC=1240L,OHC=4063L)[[lineage]])
  obj <- CreateSeuratObject(counts=rna[,ids,drop=FALSE],meta.data=m)
  obj <- NormalizeData(obj,verbose=FALSE)
  obj <- FindVariableFeatures(obj,nfeatures=p$features,verbose=FALSE)
  hvg <- VariableFeatures(obj)
  obj <- ScaleData(obj,features=hvg,verbose=FALSE)
  obj <- RunPCA(obj,features=hvg,npcs=p$pca_dims,seed.use=p$seed,verbose=FALSE)

  split_obj <- obj
  group <- factor(split_obj[[]][[p$batch_field]])
  split_obj[["RNA"]] <- split(split_obj[["RNA"]],f=group,layers=c("counts","data"))
  set.seed(p$seed)
  split_obj <- IntegrateLayers(split_obj,method=CCAIntegration,orig.reduction="pca",
     new.reduction="integrated.cca",features=hvg,dims=seq_len(p$cca_anchor_dims),
     dims.to.integrate=seq_len(p$cca_output_dims),k.score=p$k_score,k.weight=p$k_weight,
     verbose=FALSE)
  z <- Embeddings(split_obj[["integrated.cca"]])[ids,,drop=FALSE]
  stopifnot(all(is.finite(z)),ncol(z)==p$cca_output_dims)
  rm(split_obj)

  out <- file.path(result,lineage)
  plot_dir <- file.path(out,"plot_data")
  dir.create(plot_dir,recursive=TRUE,showWarnings=FALSE)
  latent_file <- file.path(plot_dir,"cca_coordinates.csv")
  write.csv(data.frame(cell_barcode=ids,z),latent_file,row.names=FALSE)
  # The selected layouts used the CCA coordinates as exported to CSV.
  exported <- read.csv(latent_file,row.names=1,check.names=FALSE)
  z <- as.matrix(exported[ids,,drop=FALSE])
  obj[["integrated.cca"]] <- CreateDimReducObject(embeddings=z,assay="RNA",key="CCA_")
  umap <- RunUMAP(z[,seq_len(p$umap_dims),drop=FALSE],assay="RNA",umap.method="uwot",
       n.neighbors=p$n_neighbors,min.dist=p$min_dist,metric=p$metric,seed.use=p$seed,
       repulsion.strength=p$repulsion_strength,spread=p$spread,
       local.connectivity=p$local_connectivity,negative.sample.rate=p$negative_sample_rate,
       verbose=FALSE)
  obj[["umap"]] <- umap
  xy <- Embeddings(umap)[ids,,drop=FALSE]
  stopifnot(all(is.finite(xy)))
  write.csv(data.frame(cell_barcode=ids,m,UMAP1=xy[,1],UMAP2=xy[,2]),
            file.path(plot_dir,"umap_coordinates.csv"),row.names=FALSE)
  writeLines(hvg,file.path(plot_dir,"rna_variable_features.txt"))
  saveRDS(obj,file.path(out,paste0(lineage,"_CCA.rds")))
  message(lineage," ",p$selected_version," ",length(ids)," cells")
  rm(obj)
  invisible(gc())
}
writeLines(capture.output(sessionInfo()),file.path(result,"sessionInfo.txt"))
