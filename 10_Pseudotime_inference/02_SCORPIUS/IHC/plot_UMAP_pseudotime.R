# Hair cell pseudotime (IHC) | Color CCA-derived UMAP coordinates by oriented SCORPIUS time.
pdf_width=5;pdf_height=5;point_size=.75;field="Pseudotime_CCA";stem="UMAP_pseudotime"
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
a=read.csv("plot_data/cells.csv")
lut=read.csv("plot_data/cell_colors.csv")
a$type=factor(a$newtype_final,lut$id,lut$label)
# Use barcode order for consistent point layering across views.
a=a[order(a$cell_barcode),]
p=ggplot(a,aes(UMAP1,UMAP2))+geom_point(aes(color=.data[[field]]),size=point_size,stroke=0)+
 coord_equal()+labs(x="UMAP 1",y="UMAP 2",color=NULL)+theme(axis.text=element_blank(),axis.ticks=element_blank())
if(field=="type")p=p+scale_color_manual(values=setNames(lut$color,lut$label)) else
 p=p+scale_color_viridis_c(option="magma",limits=c(0,1),breaks=c(0,.5,1),name="Pseudotime")
p=p+theme(panel.spacing=grid::unit(0,"pt"),legend.key.height=grid::unit(12,"pt"))
draw_pair(stem,function(){
 library(grid)
 grid.newpage()
 print(p+theme(legend.position="none"),vp=viewport(y=.56,height=.88))
 if(show_legend){
  tab=ggplotGrob(p)
  key=which(tab$layout$name%in%c("guide-box","guide-box-bottom"))
  pushViewport(viewport(y=.064,height=.128))
  grid.draw(tab$grobs[[key[1]]]);popViewport()
 }
})
