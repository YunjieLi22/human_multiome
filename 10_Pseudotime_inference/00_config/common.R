# Hair cell pseudotime | Share plot styling and paired PDF and PNG rendering across pseudotime views.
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
