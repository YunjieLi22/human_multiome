# Cochlear hearing-variant analysis

## Panel guide

[Figure index](../README.md) · [Overlap analysis](analysis/run_all.R) · [Disease evidence](analysis/run_revision.R)

| Panel | Prepare | Render |
| --- | --- | --- |
| 7D | [Match variant-peak pairs and RNA](heatmap/code/prepare.py) | [Paired heatmap](heatmap/code/draw.py) |
| 7E | [Select network evidence](grn_plot/prepare.py) | [TF-peak-gene network](grn_plot/plot.py) |
| 7F | [Aggregate fragments](ccre/code/coverage.py) and [align records](ccre/code/source_data.py) | [Locus tracks](ccre/code/plot.py) |
| 7G | [Compare motif windows](ccre/code/scan.py) | [Allele display](ccre/code/plot.py) |

Use the prepared figure workspace to redraw the published panels. Use the upstream analysis workspace to recompute variant evidence. A dedicated S11F rendering entry has not been confirmed. The overlap workflow fingerprints scripts for cache reuse, so comment changes can trigger recomputation on the next run.

The two illustrated GJB locus alleles were classified as variants of uncertain significance in the archived records. A positive alternate-minus-reference score indicates a higher predicted motif match. Neither the score nor gene-list membership establishes clinical pathogenicity.

The workflow follows the Methods in analysis order. The three final figure
families are **heatmap**, **grn_plot** and **ccre**. The heatmap folder contains the final variant–peak preparation.

## 1. Variant sources and reference

Obtain the All GDC Variants archive from https://www.gdcdb.net/download,
ClinVar records from https://www.ncbi.nlm.nih.gov/clinvar/ and HPO resources
from https://hpo.jax.org/. Obtain GENCODE v48 GRCh38 annotation from
https://www.gencodegenes.org/human/release_48.html. Record release dates and
source assemblies. The scripts consume downloaded files; they do not download
these resources automatically.

- Both steps read `PROJECT/data/gdc_variant.gz`. The overlap analysis in
  `analysis/run_all.R` calls `prepare_gdc_shards.sh` and `select_gdc.awk` to
  make `tmp/gdc_shards/gdc_1.tsv` and the other chromosome tables, along with
  `read_counts.tsv` and `complete`. This step uses Bash, gzip, awk and GNU
  coreutils. Leave `GDC_STAGING` unset for automatic preparation.
- `analysis/prepare_inputs.py gdc` separately creates compressed disease
  annotation tables such as `gdc_chr1.tsv.gz` for `run_revision.R`. The
  `clinvar` step extracts single-allele GRCh38 ClinVar records.
- `analysis/01_prepare_variants.R`: split alternate alleles,
  check reference bases and normalize against hg38. Its liftOver function
  handles DVPred hg19 records. GDC records are expected in GRCh38 coordinates.
  Check the source assembly before using the GDC shard.
- `analysis/update_disease_supported.py`: associate
  ClinVar conditions with hearing HPO descendants of HP:0000365, including
  exact MONDO/OMIM mappings. It also records legacy hearing-name matches.
  Required references are `results/disease_supported/references/hp.obo`,
  `phenotype.hpoa` and `mondo.sssom.tsv` in the working directory.
- `analysis/variant_evidence.R` annotates coding and
  splice evidence, including optional SpliceAI. The revised analysis uses
  strict noncoding evidence for its candidate groups. The final heatmap uses
  the six labels Splice, Frameshift/Start/Stop, Missense, Synonymous,
  Noncoding and Other from the prepared variant tables. The current scripts do
  not establish a complete consequence annotation pipeline for every GDC
  allele. Supply the annotated tables to reproduce those six classes.

## 2. Variant–peak–gene links

- `analysis/02_prepare_regulatory_regions.R` and
  `03_overlap_analysis.R` prepare regions and use GenomicRanges for overlaps.
- `04_integrate_evidence.R` and `05_celltype_annotation.R` integrate
  target genes and subtype cCRE annotations. The revised
  `analysis/regulatory_evidence.R` filters P2G
  correlation > 0.25 and FDR < 0.05.
- `run_revision.R` combines the revised evidence with the variant overlap tables.
  The final variant–peak grouping is implemented in
  `heatmap/code/links.py` and `heatmap/code/prepare.py`. Run preparation
  from the heatmap directory with GWAS_RNA_MEAN pointing to the original
  rna_mean_spm.tsv. The heatmap pairs variant–peak subtype significance
  with target RNA Z-scores. Syndromic and nonsyndromic gene
  selections are supplied by the prepared source tables.

From the writable analysis working directory, run `update_disease_supported.py`
and then `export_disease_results_csv.py` from the analysis code directory.
The exporter converts the disease tables to CSV and checks each row against
its source. The P2G motif analysis and locus tracks use
`results/disease_supported/csv/p2g.csv`. The P/LP subset is exported separately.

## 3. Motifs and subtype networks

- `analysis/run_motifs.R` uses motifbreakR with log
  scoring and P threshold 1e-4. It scans ranked subsets of the revised
  evidence, using JASPAR and HOCOMOCO matrices. `analysis/motif_helpers.R` supplies motif helpers used by the P2G and locus scripts.
- `p2g_motif.R` and related summary scripts produce motif evidence for P2G
  links. Delta percent is the alternate minus reference relative score.
- `grn_plot/prepare.py` assembles the final network tables, retaining strong
  predictions with TF expression in >30% of subtype cells and log2FC >= 0.25.
  It uses the curated workbook and existing motif and expression tables.
- `grn_plot/plot.py` renders the TF–peak–target network.

## 4. Representative locus tracks

- `ccre/code/fragments.py`, `coverage.py` and `source_data.py` prepare
  locus fragments, library depth and subtype tracks. Coverage is normalized
  per million fragments and Gaussian smoothed.
- `ccre/code/motifs.R`, `pvalues.R` and `variants_original.R` preserve
  motif and variant processing for the representative MSDC GJB2/GJB6 locus.
  Gene models are read from the supplied GENCODE GTF.
- To regenerate the motif comparison, first prepare the GRN tables. From
  `ccre/`, run `Rscript code/motifs.R`, `Rscript code/pvalues.R` and
  `python code/scan.py` in order. The scan writes `data/motif_comparison.csv`
  for `source_data.py` and `plot.py`. Run `source_data.py` after fragment
  extraction and motif comparison to generate the variant map.
- `ccre/code/plot.py` renders the locus tracks, P2G links, variant sites and
  reference/alternate motif matches.

## Final plotting entry points

Run from the corresponding directory in a prepared workspace:

- `heatmap`: `python code/draw.py`
- `grn_plot`: `python plot.py`
- `ccre`: `python code/plot.py`

## Inputs and execution

`prepare_workspace.py --source INPUT_PROJECT --workspace NEW_WORKSPACE`
copies finalized input tables and organized code into a new empty workspace.
It links source data and finalized result inputs for reading. It does not
rebuild upstream results. Set ARIAL_FONT_DIR to the directory containing
arial.ttf and arialbd.ttf. Set GWAS_FRAGMENTS to the fragment directory when
rebuilding locus coverage. Some intermediate cCRE fragment extracts must also
be prepared before running source_data.py.

For an upstream rebuild, set `GWAS_CODE_ROOT` to the absolute path of the
analysis directory and `GWAS_CHAIN_FILE` to the hg19-to-hg38 chain. Set
`PROJECT` to the absolute project directory containing `data/`. Use a new
writable output directory directly under that project, separate from any
linked figure inputs. Supply the original reference tables in `PROJECT/data`
and put `gencode.gtf.gz` and `clinvar_rcv.xml.gz` in `PROJECT/analysis_work`
before running these commands.

```bash
export GWAS_ANALYSIS_WORK="$PROJECT/analysis_work"
mkdir -p "$GWAS_ANALYSIS_WORK"
cd "$GWAS_ANALYSIS_WORK"
Rscript "$GWAS_CODE_ROOT/run_all.R"
for step in gdc clinvar matrix; do
  python "$GWAS_CODE_ROOT/prepare_inputs.py" "$step" "$PROJECT" "$GWAS_ANALYSIS_WORK"
done
Rscript "$GWAS_CODE_ROOT/run_revision.R" "$PROJECT" "$GWAS_ANALYSIS_WORK"
```

For the optional CTX extraction step, supply `ctx_motif_tf.tsv` in the same
workspace and run `prepare_inputs.py ctx` with the same project and work paths.
The HPO update and P2G motif scripts expect this writable directory to
contain `results` and `tmp`. See each script for additional inputs.

For plotting in a prepared workspace, set GWAS_CODE_ROOT to
NEW_WORKSPACE/fina/analysis and GWAS_RESULTS_ROOT to NEW_WORKSPACE/inputs.
GWAS_RESULTS_ROOT contains the finalized results and GENCODE GTF.
Set GWAS_RNA_MEAN to the original rna_mean_spm.tsv for heatmap preparation.

The final figures use the original curated workbook and prepared tables.
The revised HPO evidence workflow is not automatically substituted into
those tables. Therefore the two workflows should not be assumed to produce
identical figures. Association links and motif predictions do not establish
causality.

Methods specify R 4.2.3, Python 3.10.13, Matplotlib 3.9.2, GenomicRanges
1.50.0, motifbreakR 2.12.3 and MotifDb 1.40.0. These versions were not
verified in an execution environment. No analysis, tests or rendering were
run during organization.
