# Hair cell pseudotime | Draw ordered gene-by-bin matrices with stage annotations.
suppressPackageStartupMessages(library(ComplexHeatmap))
library(grid)
m=read.csv("plot_data/gene_order.csv")
lut=read.csv("plot_data/cell_colors.csv")
st=droplevels(factor(m$stage,lut$id,lut$label))
pal=list(RNA=rna_colors,GAS=gas_colors,Motif=cols)
titles=c(RNA="Gene expression",GAS="Gene activity score",Motif="Motif enrichment")
keys=if(triple)names(pal) else c("RNA","GAS")
draw_pair(stem,function(){
 h=rowAnnotation(Stage=st,col=list(Stage=setNames(lut$color,lut$label)),show_annotation_name=F,width=unit(2.5,"mm"),show_legend=show_legend,annotation_legend_param=list(Stage=list(labels_gp=gpar(fontsize=legend_font_size))))
 for(k in keys){
  x=as.matrix(read.csv(paste0("plot_data/",k,".csv"),row.names=1,check.names=F))[m$display_gene,,drop=F]
  h=h+Heatmap(x,name=k,col=circlize::colorRamp2(seq(0,1,length.out=length(pal[[k]])),pal[[k]],space="RGB"),
  row_split=st,cluster_rows=F,cluster_columns=F,cluster_row_slices=F,row_title=NULL,row_gap=unit(1.5,"mm"),
  column_title=titles[[k]],column_title_gp=gpar(fontsize=font_size+1),column_labels=1:10,column_names_rot=0,
  column_names_gp=gpar(fontsize=axis_font_size),show_row_names=show_gene_names && k==tail(keys,1),
  row_names_gp=gpar(fontsize=gene_font_size),use_raster=FALSE,show_heatmap_legend=show_legend,
  heatmap_legend_param=list(at=c(0,.5,1),labels_gp=gpar(fontsize=legend_font_size)))
 }
 draw(h,column_sub_title="CCA pseudotime bin (early to late)")
})
