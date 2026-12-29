library(ggplot2)
CT_ORDER <- c("RMC1", "RMC2", "RPC", "Mitotic RPC", "MPC", "MC", "FPC", "Mitotic FPC",
              "ISC/IDC", "KOC", "RC", "MSDC", "SDC", "HC", "OSC/HeC",
              "SERPINE2+ Fib", "CA10+ Fib", "PDZRN4+ Fib", "INPP4B+ Fib", "NRG1+ Fib",
              "GPM6A+ Fib", "FOXD1+ Fib", "NDST+ Fib", "GPC3+ Fib", "Mitotic Fib",
              "PSAP+ M", "BMP5+ M", "SOX6+ M", "Mitotic+ M",
              "ENG+ EnC", "TRPM3+ EnC", "Mitotic EnC", "EGF+ EnC",
              "PLP1+ GC", "GRIK1+ GC", "Mitotic GC", "EYA4+ GC",
              "MeC", "Pericyte", "SGN")
trait_order=c('all_HL_genes_combined','autosomal.dominant.nonsyndromic','autosomal.recessiv.nonsyndromic',
'X-Linked.Nonsyndromic','Mitochondrial.Nonsyndromic','Auditory.Neuropathy','Modifiers',
'Otosclerosis',
'Alport.Syndrome','Branchio_Oto_Renal.Syndrome','CHARGE.Syndrome','Heimler.Syndrome','Jervell_Lange_Nielsen.Syndrome',
'Norrie.Syndrome','Pendred.Syndrome','Perrault.Syndrome','Stickler.Syndrome','Treacher.Syndrome','Usher.Syndrome','Waardenburg.Syndrome')

plot_enrichment <- function(panel, week) {
  meta <- read.csv("result/scDRS_meta_analysis_R.csv")
  stopifnot(all(c("timepoint", "trait", "celltype", "frac_fdr",
                  "p_stouffer_enrich") %in% names(meta)))
  d <- subset(meta, timepoint == paste0(week, "W") & celltype != "Bone")
  keep <- d$celltype %in% CT_ORDER & d$trait %in% trait_order
  if (any(!keep)) message(sum(!keep), " rows outside the notebook display order")
  d <- d[keep, ]
  stopifnot(nrow(d) > 0, !anyDuplicated(d[c("celltype", "trait")]))
  d$celltype <- factor(d$celltype, levels = CT_ORDER)
  d$trait <- factor(d$trait, levels = rev(trait_order))
  d$neglog2p <- -log2(pmax(d$p_stouffer_enrich, .Machine$double.xmin))
  p <- ggplot(d, aes(celltype, trait, size = neglog2p)) +
    geom_point(aes(colour = frac_fdr)) +
    scale_colour_gradientn(colours = c("white", "#b61d2d"), name = "Cell ratio",
                           limits = c(0, 0.02), oob = scales::squish) +
    geom_point(data = subset(d, p_stouffer_enrich < 0.05), colour = "black", shape = 1) +
    scale_size_continuous(name = "-log2(p)") +
    labs(x = NULL, y = NULL, title = sprintf("Spatial deafness gene enrichment (%d PCW)", week)) +
    theme(axis.line = element_line(colour = "black"),
          axis.text.x = element_text(angle = 45, hjust = 1, size = 10, face = "bold"),
          axis.text.y = element_text(colour = "black", size = 9),
          plot.title = element_text(face = "bold"))
  prefix <- sprintf("result/%s_%dPCW", panel, week)
  ggsave(paste0(prefix, ".pdf"), p, width = 13, height = 6)
  ggsave(paste0(prefix, ".png"), p, width = 13, height = 6, dpi = 180)
}
