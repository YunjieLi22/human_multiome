# Hair cell pseudotime | Plot fitted expression, activity and motif signals along pseudotime.
d=read.csv("plot_data/curves.csv")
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
