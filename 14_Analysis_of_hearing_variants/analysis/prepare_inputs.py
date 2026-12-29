# Hearing-associated variants | Prepare disease annotations and donor summaries for the revised variant analysis.
"""Prepare source-level records and donor-level signals for the GDC revision."""
import argparse
from contextlib import ExitStack
import csv
import gzip
from pathlib import Path
import xml.etree.ElementTree as ET


GDC_FIELDS = ("CHROM POS REF ALT CDGC_diagnosis diagnosis DVD_pathogenicity Phenotype_dvd "
              "pub_dvd Clinvar_CLNSIG Clinvar_CLNSIG2 Clinvar_CLNREVSTAT Phenotype_clinvar "
              "HGMD_Variantclass HGMD_Variantclass2 HGMD_Phenotype "
              "gnomAD_AF_POPMAX gnomAD_AN_POPMAX").split()
CHROMS = [f"chr{x}" for x in [*range(1, 23), "X", "Y", "M"]]


# These compressed records are separate from the uncompressed overlap projections.
def gdc_rows(project, work):
    with gzip.open(project / "data/gdc_variant.gz", "rt", encoding="utf-8") as src, ExitStack() as stack:
        header = next(src).rstrip("\n").split("\t")
        indices = [header.index(field) for field in GDC_FIELDS]
        outputs = {}
        rejected = 0
        for line, raw_line in enumerate(src, 2):
            row = raw_line.rstrip("\n").split("\t")
            if len(row) != len(header):
                rejected += 1
                continue
            chrom = row[indices[0]].removeprefix("chr")
            chrom = "chr" + ("M" if chrom == "MT" else chrom)
            if chrom not in CHROMS:
                continue
            if chrom not in outputs:
                dst = stack.enter_context(gzip.open(work / f"gdc_{chrom}.part.gz", "wt", newline=""))
                outputs[chrom] = csv.writer(dst, delimiter="\t", lineterminator="\n")
                outputs[chrom].writerow(["source_line", *GDC_FIELDS])
            outputs[chrom].writerow([line, *(row[i] for i in indices)])
    for chrom in outputs:
        (work / f"gdc_{chrom}.part.gz").replace(work / f"gdc_{chrom}.tsv.gz")
    print(f"GDC raw malformed rows: {rejected}")


def text_at(node, *paths):
    for path in paths:
        val = (node.findtext(path) or "").strip()
        if val:
            return val
    return ""


def clinvar_records(work):
    src = work / "clinvar_rcv.xml.gz"
    part = work / "clinvar_records.part.gz"
    with gzip.open(src, "rb") as xml, gzip.open(part, "wt", newline="") as dst:
        output = csv.writer(dst, delimiter="\t", lineterminator="\n")
        output.writerow("chr pos ref alt rcv vcv condition_id disease classification review_status".split())
        events = ET.iterparse(xml, events=("start", "end"))
        _, root = next(events)
        count = 0
        for event, record in events:
            if event != "end" or record.tag != "ClinVarSet":
                continue
            assertion = record.find("ReferenceClinVarAssertion")
            if assertion is not None:
                accession = assertion.find("ClinVarAccession")
                measure_set = assertion.find("MeasureSet")
                trait_set = assertion.find("TraitSet")
                measures = [] if measure_set is None else measure_set.findall("Measure")
                if len(measures) == 1 and accession is not None and trait_set is not None and len(trait_set.findall("Trait")) == 1:
                    trait = trait_set.find("Trait")
                    names = trait.findall("Name/ElementValue")
                    name = next((n.text for n in names if n.get("Type") == "Preferred"), "")
                    ids = "|".join(sorted({f"{x.get('DB')}:{x.get('ID')}" for x in trait.findall("XRef")
                                           if x.get("DB") and x.get("ID")}))
                    classification = text_at(assertion, "Classifications/GermlineClassification/Description",
                                             "Classifications/GermlineClassification/Classification",
                                             "ClinicalSignificance/Description")
                    review = text_at(assertion, "Classifications/GermlineClassification/ReviewStatus",
                                     "ClinicalSignificance/ReviewStatus")
                    for location in measures[0].findall(".//SequenceLocation"):
                        if location.get("Assembly") != "GRCh38":
                            continue
                        pos, ref, alt = (location.get(k, "") for k in
                                         ("positionVCF", "referenceAlleleVCF", "alternateAlleleVCF"))
                        chrom = "chr" + location.get("Chr", "").replace("MT", "M")
                        if chrom not in CHROMS or not all((pos, ref, alt, classification, name)):
                            continue
                        rcv = ".".join(filter(None, [accession.get("Acc"), accession.get("Version")]))
                        vcv = ".".join(filter(None, [measure_set.get("Acc"), measure_set.get("Version")]))
                        output.writerow([chrom, pos, ref, alt, rcv, vcv, ids,
                                         " ".join(name.split()), classification, review])
                        count += 1
            root.clear()
        if count == 0:
            raise ValueError("No single-allele GRCh38 germline records parsed. Check the ClinVar RCV XML schema.")
    part.replace(work / "clinvar_records.tsv.gz")
    print(f"ClinVar single-allele GRCh38 records: {count}")


def strings(node):
    import h5py
    import numpy as np

    if isinstance(node, h5py.Dataset):
        return node.asstr()[...]
    categories = strings(node["categories"])
    codes = node["codes"][...]
    out = np.full(len(codes), "", dtype=object)
    out[codes >= 0] = categories[codes[codes >= 0]]
    return out


def splice_scores(work, sources):
    part = work / "spliceai.part.gz"
    with gzip.open(part, "wt", newline="") as dst:
        writer = csv.writer(dst, delimiter="\t", lineterminator="\n")
        writer.writerow(["variant_key", "splice_delta", "splice_gene", "splice_source"])
        for source in sources:
            opener = gzip.open if source.name.endswith(".gz") else open
            with opener(source, "rt", encoding="utf-8") as stream:
                for line in stream:
                    if line.startswith("#"):
                        continue
                    chrom, pos, _, ref, alt, _, _, info, *_ = line.rstrip("\n").split("\t")
                    chrom = "chr" + chrom.removeprefix("chr").replace("MT", "M")
                    if chrom not in CHROMS or "," in alt:
                        continue
                    field = next((x.split("=", 1)[1] for x in info.split(";") if x.startswith("SpliceAI=")), "")
                    for annotation in filter(None, field.split(",")):
                        allele, gene, *scores = annotation.split("|")
                        delta = [float(x) for x in scores[:4] if x not in ("", ".")]
                        if allele == alt and len(delta) == 4 and all(0 <= d <= 1 for d in delta):
                            writer.writerow([f"{chrom}:{pos}:{ref}:{alt}", max(delta), gene, source.name])
    part.replace(work / "spliceai.tsv.gz")


# Map motif identifiers to sets because several TFs can share a binding model.
def ctx_records(project, work):
    import h5py

    with (work / "ctx_motif_tf.tsv").open(encoding="utf-8", newline="") as stream:
        motif_to_tf = {}
        for row in csv.DictReader(stream, delimiter="\t"):
            motif_to_tf.setdefault(row["motif_id"], set()).add(row["TF"].upper())
    part = work / "ctx_tf_regions.part.gz"
    with h5py.File(project / "data/reh_scenicplus_output/CTX_results.hdf5") as ctx, \
            gzip.open(part, "wt", newline="") as dst:
        writer = csv.writer(dst, delimiter="\t", lineterminator="\n")
        writer.writerow(["TF", "region", "motif_id", "region_set"])
        for name, group in ctx.items():
            if "motif_hits/region_set" not in group:
                continue
            for motif, hits in group["motif_hits/region_set"].items():
                if motif not in motif_to_tf:
                    continue
                for region in strings(hits):
                    chrom, boundaries = region.split(":")
                    start, end = boundaries.split("-")
                    for tf in sorted(motif_to_tf[motif]):
                        writer.writerow([tf, f"{chrom}:{int(start) + 1}-{end}", motif, name])
    part.replace(work / "ctx_tf_regions.tsv.gz")


def summarize_matrix(mod, modality, donor_field, donor_map, destination):
    import h5py
    import numpy as np
    from scipy.sparse import csr_matrix

    obs = mod["obs"]
    subtype = strings(obs["subtype"])
    sample = strings(obs[donor_field])
    if donor_map:
        missing = set(sample) - set(donor_map)
        if missing:
            raise ValueError(f"{modality}: samples missing from donor map: {sorted(missing)}")
    donor = np.array([donor_map.get(value, value) for value in sample])
    features = strings(mod["var"]["_index"])
    labels = sorted(set(zip(donor, subtype)) - {pair for pair in zip(donor, subtype) if "" in pair})
    lookup = {pair: i for i, pair in enumerate(labels)}
    groups = np.array([lookup.get(pair, -1) for pair in zip(donor, subtype)])
    cells = np.bincount(groups[groups >= 0], minlength=len(labels))
    x = mod["X"]
    matrix_type = x.attrs.get("encoding-type", "")
    if isinstance(x, h5py.Group) and matrix_type not in ("csc_matrix", "csr_matrix"):
        raise ValueError(f"{modality}: unsupported sparse encoding {matrix_type}")
    if tuple(x.shape if isinstance(x, h5py.Dataset) else x.attrs["shape"]) != (len(donor), len(features)):
        raise ValueError(f"{modality}: matrix axes do not match obs/var")
    summed = np.zeros((len(labels), len(features)), dtype=np.float64)
    detected = np.zeros(summed.shape, dtype=np.int32)
    totals = np.zeros(len(labels), dtype=np.float64)
    if matrix_type == "csc_matrix":
        pointers = x["indptr"][...]
        for j in range(len(features)):
            lo, hi = pointers[j:j + 2]
            data = x["data"][lo:hi]
            if np.any(~np.isfinite(data) | (data < 0)):
                raise ValueError(f"{modality}: signals must be finite and nonnegative")
            g = groups[x["indices"][lo:hi]]
            keep = (g >= 0) & (data > 0)
            summed[:, j] = np.bincount(g[keep], weights=data[keep], minlength=len(labels))
            detected[:, j] = np.bincount(g[keep], minlength=len(labels))
        totals[:] = summed.sum(axis=1)
    else:
        pointers = None if isinstance(x, h5py.Dataset) else x["indptr"][...]
        for lo in range(0, len(donor), 64):
            hi = min(lo + 64, len(donor))
            block = x[lo:hi, :] if pointers is None else csr_matrix(
                (x["data"][pointers[lo]:pointers[hi]], x["indices"][pointers[lo]:pointers[hi]],
                 pointers[lo:hi + 1] - pointers[lo]), shape=(hi - lo, len(features))).toarray()
            if np.any(~np.isfinite(block) | (block < 0)):
                raise ValueError(f"{modality}: signals must be finite and nonnegative")
            for g in np.unique(groups[lo:hi]):
                if g < 0:
                    continue
                selected = block[groups[lo:hi] == g]
                summed[g] += selected.sum(axis=0)
                detected[g] += (selected > 0).sum(axis=0)
                totals[g] += selected.sum()
    part = destination.with_suffix(".part.gz")
    with gzip.open(part, "wt", newline="") as dst:
        output = csv.writer(dst, delimiter="\t", lineterminator="\n")
        output.writerow("feature replicate replicate_type subtype n_cells signal_per_million detection_fraction".split())
        for i, (individual, celltype) in enumerate(labels):
            signal = summed[i] * 1e6 / totals[i] if totals[i] else np.zeros(len(features))
            output.writerows(zip(features, [individual] * len(features),
                                 ["donor" if donor_map else "sample"] * len(features), [celltype] * len(features),
                                 [cells[i]] * len(features), signal, detected[i] / cells[i]))
    part.replace(destination)


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("step", choices=("gdc", "clinvar", "matrix", "splice", "ctx"))
    parser.add_argument("project", type=Path)
    parser.add_argument("work", type=Path)
    parser.add_argument("--atac-donor", default="orig.ident")
    parser.add_argument("--rna-donor", default="orig.ident")
    parser.add_argument("--splice-vcf", type=Path, nargs="+")
    args = parser.parse_args()
    args.work.mkdir(parents=True, exist_ok=True)
    if args.step == "gdc":
        gdc_rows(args.project, args.work)
    elif args.step == "clinvar":
        clinvar_records(args.work)
    elif args.step == "splice":
        if not args.splice_vcf:
            parser.error("splice requires --splice-vcf with normalized GRCh38 data")
        splice_scores(args.work, args.splice_vcf)
    elif args.step == "ctx":
        ctx_records(args.project, args.work)
    else:
        import h5py
        mapping = args.work / "sample_to_donor.tsv"
        donor_map = {}
        if mapping.exists():
            with mapping.open(encoding="utf-8", newline="") as stream:
                for row in csv.DictReader(stream, delimiter="\t"):
                    if not row["donor"] or row["sample"] in donor_map:
                        raise ValueError("The sample-to-donor map must have one nonempty donor per sample")
                    donor_map[row["sample"]] = row["donor"]
        with h5py.File(args.project / "data/reh_scenicplus_output/GEX_ACC_mudata.h5mu") as data:
            for modality, label, donor in [("scATAC", "atac", args.atac_donor),
                                           ("scRNA", "rna", args.rna_donor)]:
                summarize_matrix(data["mod"][modality], label, donor, donor_map, args.work / f"{label}_donor.tsv.gz")


if __name__ == "__main__":
    main()
