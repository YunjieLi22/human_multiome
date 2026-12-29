# Project the GDC fields used for allele normalization and interval overlaps.
BEGIN {
  FS = OFS = "\t"
  columns = "CHROM POS REF ALT Consequence Impact SYMBOL transcript cDNA protein all_consequence dbSNP CDGC_diagnosis diagnosis DVD_pathogenicity Phenotype_dvd Clinvar_CLNREVSTAT Clinvar_CLNSIG Clinvar_CLNSIG2 Phenotype_clinvar DVPred HGMD_Variantclass HGMD_Variantclass2 HGMD_Phenotype HGMD_END HGMD_SVTYPE gnomAD_AF gnomAD_AF_EAS gnomAD_AF_NFE gnomAD_AF_POPMAX BBJ_AF ChinaMAP_AF WBBC_AF CADD_PHRED REVEL_RAW CHROM_19 POS_19"
  count = split(columns, chosen, " ")
}
NR == 1 {
  sub(/\r$/, "", $NF)
  expected = NF
  for (i = 1; i <= NF; ++i) idx[$i] = i
  for (i = 1; i <= count; ++i) {
    if (!(chosen[i] in idx)) { print "Missing field " chosen[i] > "/dev/stderr"; failed = 1; exit 2 }
    field[i] = idx[chosen[i]]
  }
  header = "source_line"
  for (i = 1; i <= count; ++i) header = header OFS chosen[i]
  next
}
NF != expected {
  ++bad
  if (bad <= 50) print NR, NF, expected > (out "/malformed_sample.tsv")
  next
}
{
  chrom = $(idx["CHROM"])
  sub(/^chr/, "", chrom)
  if (chrom == "MT") chrom = "M"
  if (chrom !~ /^([1-9]|1[0-9]|2[0-2]|X|Y|M)$/) chrom = "other"
  path = out "/gdc_" chrom ".tsv"
  if (!(path in opened)) { print header > path; opened[path] = 1 }
  row = NR
  for (i = 1; i <= count; ++i) row = row OFS $(field[i])
  sub(/\r$/, "", row)
  print row > path
  ++good
}
END {
  print "input_data_rows", NR-1 > (out "/read_counts.tsv")
  print "parsed_rows", good+0 > (out "/read_counts.tsv")
  print "malformed_rows", bad+0 > (out "/read_counts.tsv")
  if (NR < 2 || !good || failed) exit 2
}
