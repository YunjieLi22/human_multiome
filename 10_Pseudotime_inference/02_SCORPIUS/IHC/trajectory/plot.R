# Hair cell pseudotime (IHC) | Project the inferred time course onto UMAP for Figure 4P.
pdf_width=4.2
pdf_height=3.55
png_dpi=600
point_size=0.93
line_width=1.15
endpoint_size=7
label_size=4.1
red="#ED2024"
span=0.6
library(ggplot2)
arg=grep("^--file=",commandArgs(),value=T)
if(length(arg))setwd(dirname(normalizePath(sub("^--file=","",arg[1]))))
d=read.csv("plot_data/cells.csv")
stopifnot(!anyDuplicated(d$cell_barcode), all(d$Pseudotime_CCA>=0 & d$Pseudotime_CCA<=1))
project_curve_2d <- function(emb2d, pseudotime, span = 0.6, n_grid = 200) {
  df <- data.frame(x = emb2d[, 1], y = emb2d[, 2], pt = as.numeric(pseudotime))
  df <- df[is.finite(df$x) & is.finite(df$y) & is.finite(df$pt), , drop = FALSE]
  t_lo <- stats::quantile(df$pt, probs = 0.005, names = FALSE)
  t_hi <- stats::quantile(df$pt, probs = 0.995, names = FALSE)
  # Fit the two coordinates independently on a common grid of pseudotime values.
  grid_df <- data.frame(pt = seq(t_lo, t_hi, length.out = n_grid))
  fit_x <- stats::loess(x ~ pt, data = df, span = span, degree = 1)
  fit_y <- stats::loess(y ~ pt, data = df, span = span, degree = 1)
  grid_df$x <- stats::predict(fit_x, newdata = grid_df)
  grid_df$y <- stats::predict(fit_y, newdata = grid_df)
  grid_df[is.finite(grid_df$x) & is.finite(grid_df$y), , drop = FALSE]
}
curve=project_curve_2d(d[,c("UMAP1","UMAP2")],d$Pseudotime_CCA,span)
stopifnot(nrow(curve)==200,all(diff(curve$pt)>0))
write.csv(curve,"plot_data/trajectory.csv",row.names=F)
ends=curve[c(1,nrow(curve)),];ends$label=c("0","1")
p=ggplot(d,aes(UMAP1,UMAP2))+
 geom_point(aes(color=Pseudotime_CCA),shape=16,size=point_size)+
 scale_color_viridis_c(option="magma",limits=c(0,1))+
 geom_path(data=curve,aes(x,y),color=red,linewidth=line_width,lineend="round")+
 geom_point(data=ends,aes(x,y),shape=21,color=red,fill="white",size=endpoint_size,stroke=1.15)+
 geom_text(data=ends,aes(x,y,label=label),color=red,fontface="bold",size=label_size)+
 coord_equal()+theme_void()+theme(legend.position="none",plot.margin=margin(2,2,2,2))
cairo_pdf("UMAP_trajectory.pdf",pdf_width,pdf_height,bg="white")
print(p);dev.off()
png("UMAP_trajectory.png",pdf_width,pdf_height,units="in",res=png_dpi,type="cairo",bg="white")
print(p);dev.off()
