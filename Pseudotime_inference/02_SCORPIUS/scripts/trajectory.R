# Hair cell pseudotime | Orient SCORPIUS time from progenitors toward differentiated hair cells.
orient_scorpius <- function(traj, stage_factor, stage_levels) {
  med_start <- stats::median(traj$time[stage_factor == stage_levels[1]], na.rm = TRUE)
  med_end   <- stats::median(traj$time[stage_factor == stage_levels[length(stage_levels)]], na.rm = TRUE)
  rev_flag  <- FALSE
  if (med_start > med_end) {
    traj <- SCORPIUS::reverse_trajectory(traj)
    rev_flag <- TRUE
  }
  list(traj = traj, reversed = rev_flag)
}
library(Seurat)
for(l in c("IHC","OHC")){
 f=file.path("01_CCA",l,paste0(l,"_CCA.rds"))
 o=readRDS(f);ids=colnames(o)
 z=Embeddings(o,"integrated.cca")[ids,seq_len(if(l=="IHC")20 else 30)]
 set.seed(42)
 tr=orient_scorpius(SCORPIUS::infer_trajectory(z,k=4),o$newtype_final,levels(o$newtype_final))$traj
 t=as.numeric(tr$time[ids]);stopifnot(all(is.finite(t)))
 saveRDS(tr,file.path("02_SCORPIUS",l,"scorpius_trajectory.rds"))
 o$Pseudotime_CCA=t;saveRDS(o,f,compress=F)
 x=read.csv(file.path("01_CCA",l,"plot_data/umap_coordinates.csv"))
 stopifnot(identical(ids,x$cell_barcode))
 # Use barcode order to break ties before dividing the trajectory into ten bins.
 ix=order(t,ids,method="radix")
 x$Pseudotime_CCA=t;x$bin10=NA_integer_
 x$bin10[ix]=rep(1:10,length(ids)%/%10+(1:10<=length(ids)%%10))
 for(k in c("01_CCA","02_SCORPIUS"))write.csv(x,file.path(k,l,"plot_data/cells.csv"),row.names=F)
 # Figure 4P uses the same cell coordinates and inferred times.
 trajectory_dir=file.path("02_SCORPIUS",l,"trajectory","plot_data")
 dir.create(trajectory_dir,recursive=TRUE,showWarnings=FALSE)
 write.csv(x,file.path(trajectory_dir,"cells.csv"),row.names=FALSE)
 d=x[ix,c("cell_barcode","batch","sample","newtype_final","age","orig.ident","bin10")]
 d$pseudotime=t[ix];d$stage=d$newtype_final
 write.csv(d,file.path("shared_data",l,"cells.csv"),row.names=F)
}
