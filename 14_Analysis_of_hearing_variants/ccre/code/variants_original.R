# Hearing-associated variants | Recover source workbook records for the thirteen plotted allele IDs.
suppressPackageStartupMessages({library(data.table);library(readxl)})
setDTthreads(1)
src <- "../data/loss_gene_P2G_GDC6_motifbreakR.xlsx"
v <- fread("data/variant_map.csv")
v <- v[order(figure_id)]
x <- as.data.table(read_excel(src, sheet=2L,col_types="text"))
# Sheet 2 contains nonsyndromic variants. Column B holds the allele ID.
setnames(x, 2L, "variant_key")
x[,excel_row := .I+1L]
# Restore display order by allele ID before exporting source annotations.
x <- x[match(v$variant_key,x[["variant_key"]])]
stopifnot(identical(v$variant_key,x[["variant_key"]]),nrow(x)==13L,
  all(grepl("chr13:20222500-20222999",x[["P2G peak"]],fixed=TRUE)))
x[,sheet_name:="Nonsyndromic"]
x[,figure_id:=v$figure_id]
setcolorder(x,c("figure_id","sheet_name","excel_row"))
fwrite(x,"data/variant_original_records.csv",bom=TRUE,quote=TRUE)
print(names(x))
print(x[figure_id %in% c(2L,6L),lapply(.SD,function(z)substr(z,1,90)),.SDcols=1:min(12,ncol(x))])
