# Hair cell pseudotime (IHC) | Render the concordant RNA, activity and motif heatmap.
pdf_width=11;pdf_height=10;gene_font_size=8;show_gene_names=TRUE;triple=TRUE;stem="RNA_GAS_Motif"
png_dpi=600
font_family="Liberation Sans"
font_size=10
legend_font_size=9
axis_font_size=9
show_legend=TRUE
arg=grep("^--file=",commandArgs(),value=T)
if(length(arg))setwd(dirname(normalizePath(sub("^--file=","",arg[1]))))
suppressPackageStartupMessages(library(ggplot2))
theme_set(theme_classic(base_size=font_size,base_family=font_family)+theme(
 axis.text=element_text(size=axis_font_size),legend.text=element_text(size=legend_font_size),
 legend.position=if(show_legend)"bottom" else "none",strip.background=element_blank(),
 strip.text=element_text(face="italic",size=font_size+1)))
draw_pair=function(stem,fun){
 for(ext in c("pdf","png")){
  file=paste0(stem,".",ext)
  if(ext=="pdf")cairo_pdf(file,pdf_width,pdf_height,family=font_family,bg="white") else
   png(file,pdf_width,pdf_height,units="in",res=png_dpi,type="cairo",bg="white",family=font_family)
  tryCatch(fun(),finally=dev.off())
 }
}
rna_colors <- c("#07070C", "#170F36", "#37205F", "#58266D", "#79256E", "#9B2865",
  "#BA3756", "#D64B41", "#EB6528", "#F6891F", "#FCAF17", "#F6D746", "#F3F097")
gas_colors <- c("#471959", "#4A2A73", "#433D83", "#3A558C", "#306A8F", "#2A7D8F",
  "#1D8F8B", "#1EA388", "#34B67A", "#61BD66", "#8DC64C", "#BCD531", "#F2E51A")

cols=c("#4575B4","#74ADD1","#ABD9E9","#E0F3F8","#FFFFBF","#FEE090","#FDAE61","#F46D43","#D73027")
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
 # Match panel rows by display gene so all signals share the same stage order.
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
