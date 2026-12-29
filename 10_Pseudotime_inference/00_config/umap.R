# Hair cell pseudotime | Display cell type or pseudotime on the same two-dimensional coordinates.
a=read.csv("plot_data/cells.csv")
lut=read.csv("plot_data/cell_colors.csv")
a$type=factor(a$newtype_final,lut$id,lut$label)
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
