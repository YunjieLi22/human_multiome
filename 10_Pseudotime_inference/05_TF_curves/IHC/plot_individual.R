# Hair cell pseudotime (IHC) | Render one file pair per TF for the primary set.
pdf_width=4;pdf_height=3;line_width=.75;single=TRUE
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
d=read.csv("plot_data/curves.csv")
# Keep the order of the input curves when splitting the plot into TF panels.
d$gene=factor(d$gene,levels=unique(d$gene))
p=ggplot(d,aes(time,fit,color=signal,linetype=signal))+
 geom_line(linewidth=line_width)+scale_color_manual(values=c(GAS="#EE2723",RNA="#267ABD",Motif="#43B649"))+
 scale_linetype_manual(values=c(GAS="solid",RNA="dashed",Motif="dotted"))+
 labs(x="CCA pseudotime",y="Normalized score",color=NULL,linetype=NULL)+
 facet_wrap(~gene,ncol=3)
if(single){
 dir.create("individual_TFs",showWarnings=F)
 for(g in levels(d$gene))draw_pair(file.path("individual_TFs",g),function()print(p %+% subset(d,gene==g)+facet_wrap(~gene)))
}else draw_pair("TF_curves_all",function()print(p))
