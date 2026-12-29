source("common.R")
cols_reh = c("#ff9896", "#c49c94", "#99df8a",  "#28a3ff" ,"#15becf", "#afc7e8","#c4b0d5","#1f76b3"  ,"#ff7f0f",  "#d72929", "#ab40fc", "#e377c3", "#b6bd61", "#ffbb78",   "#289e67")
names(cols_reh) =  c( "RMC1" ,"RMC2" ,"RPC" ,"Mitotic RPC","MPC" ,  "MC"  , "SDC" , "Mitotic FPC", "FPC", "ISC/IDC" ,"KOC"  ,"MSDC" ,"RC", "OSC/HeC" ,"HC" )   
cols_age1 = c("#fc8d7e", "#00c5ce", "#fc7ee5")
names(cols_age1) = c("pcw10_11", "pcw14", "pcw16_17")
cols_reh <- cols_reh[types]
display <- function(x) ifelse(x == "SDC", "LSDC", as.character(x))
age_label <- c("10-11 PCW", "14 PCW", "16-17 PCW")
joint <- function() {
  library(Seurat)
  library(Signac)
  readRDS("results/reh_merge.rds")
}
