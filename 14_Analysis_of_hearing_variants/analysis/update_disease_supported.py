# Hearing-associated variants | Map clinical conditions to hearing phenotypes before exporting supported links.
"""Attach disease-condition evidence to existing GDC-cochlea branches, for every consequence."""
import csv
import gzip
import re
import shutil
from collections import Counter, defaultdict
from functools import lru_cache
from itertools import chain
from multiprocessing import Pool
from pathlib import Path

SOURCE = Path("results")
OUT = SOURCE / "disease_supported"
REF = OUT / "references"
PARTS = Path("tmp/disease_supported_chromosomes")
CHROMS = [f"chr{x}" for x in [*range(1, 23), "X", "Y", "M"]]
BRANCHES = ("p2g", "scenicplus_direct", "joint_direct")
HEARING = "HP:0000365"
HIGH_REVIEW = {"expert", "multiple_submitters"}
SINGLE_REVIEW = "criteria provided, single submitter"
TECHNICAL = ("coding_or_splice", "splice_status", "strict_noncoding", "popmax_af",
             "popmax_an", "frequency_status")
EVIDENCE = ("disease", "condition_id", "rcv", "vcv", "classification", "review_status",
            "review_tier", "status")
SOURCES = ("legacy_hearing_name", "hpo_direct_id", "hpo_exact_mondo_omim")
ANNOTATIONS = ("hearing_class", "hearing_review", "evidence_group", "baseline_high_review_p_lp",
               "hearing_match_sources", "hearing_conditions", "hearing_rcvs", "hearing_p_lp_rcvs",
               *TECHNICAL)
TRACKING = ("p2g_rows", "scenicplus_direct_rows", "joint_direct_rows", "joint_priority_rows")
LINK_COLUMNS = (
    "chr", "span_start", "span_end", "source_row", "target_gene", "target_gene_key", "region",
    "raw_region", "start1", "end1", "start2", "end2", "stable_start", "stable_end",
    "p2g_source_row", "p2g_region", "p2g_start", "p2g_end", "p2g_correlation", "p2g_fdr",
    "TF", "tf_gene_key", "eregulon", "rho_R2G", "importance_R2G", "rho_TF2G", "importance_TF2G",
    "triplet_rank", "edge_sign", "regulation", "common_start", "common_end",
    "intersection_bp", "p2g_fraction", "scenic_fraction", "shorter_fraction", "overlap_class",
    "direction", "joint_priority", "subtype", "openness", "difference_open", "atac_match", "atac_region",
    "replicate_type", "replicates_measured", "replicates_detected", "median_detection_fraction",
    "p2g_openness", "p2g_difference_open", "target_expressed", "tf_expressed",
    "target_expression_measured", "tf_expression_measured", "gene_auc", "region_auc",
)
DISEASE_COLUMNS = ("variant_key", *EVIDENCE, "legacy_hearing_name", "hearing_match_sources",
                   "hpo_disease_ids", "mondo_bridge_ids", "hpo_terms", "hpo_frequencies", "hpo_references",
                   "evidence_group", *TECHNICAL)


def table(path, comments=False):
    opener = gzip.open if path.suffix == ".gz" else open
    with opener(path, "rt", encoding="utf-8", newline="") as file:
        lines = (line for line in file if not line.startswith("#")) if comments else file
        yield from csv.DictReader(lines, delimiter="\t")


def write_table(path, header, data):
    pending = path.with_name(path.name + ".part")
    opener = gzip.open if path.suffix == ".gz" else open
    with opener(pending, "wt", encoding="utf-8", newline="") as file:
        writer = csv.writer(file, delimiter="\t", lineterminator="\n")
        writer.writerow(header)
        writer.writerows(data)
    pending.replace(path)


def join(values):
    return " | ".join(sorted({value for value in values if value}))


def disease_id(value):
    prefix, sep, number = value.strip().partition(":")
    if not sep:
        return ""
    namespace = {"OMIM": "OMIM", "MIM": "OMIM", "ORPHA": "ORPHA", "ORPHANET": "ORPHA",
                 "ORDO": "ORPHA", "MONDO": "MONDO"}.get(prefix.upper())
    if namespace and number.isascii() and number.isdigit():
        return f"{namespace}:{number}"
    return ""


def hearing_terms(path):
    children = defaultdict(set)
    aliases = {}
    key = None
    obsolete = False
    parents, alternatives = [], []

    def add_term():
        if not key or obsolete:
            return
        for parent in parents:
            children[parent].add(key)
        for other in alternatives:
            aliases[other] = key

    with path.open(encoding="utf-8") as file:
        for raw in file:
            line = raw.strip()
            if line.startswith("["):
                add_term()
                key = None
                obsolete = False
                parents, alternatives = [], []
            elif line.startswith("id: HP:"):
                key = line.split()[1]
            elif line.startswith("is_a: HP:"):
                parents.append(line.split()[1])
            elif line.startswith("alt_id: HP:"):
                alternatives.append(line.split()[1])
            elif line == "is_obsolete: true":
                obsolete = True
        add_term()
    terms = {HEARING}
    pending = [HEARING]
    while pending:
        for child in children[pending.pop()] - terms:
            pending.append(child)
            terms.add(child)
    assert len(terms) > 10, len(terms)
    return terms, aliases


def hpo_annotations(path, terms, aliases):
    found = defaultdict(set)
    with path.open(encoding="utf-8", newline="") as file:
        for line in file:
            header = line.rstrip("\r\n").lstrip("#").split("\t")
            if header[0].lower().replace("_", "") == "databaseid":
                break
        else:
            raise ValueError(f"No disease annotation header in {path}")
        for row in csv.DictReader(file, fieldnames=[x.lower().replace("_", "") for x in header],
                                  delimiter="\t"):
            term = row["hpoid"]
            term = aliases.get(term, term)
            qualifier = row["qualifier"].upper().strip()
            freq = row.get("frequency", "").strip()
            if (term not in terms or qualifier == "NOT" or row.get("aspect", "P") != "P"
                    or freq in {"HP:0040285", "0%", "0.0%"} or re.fullmatch(r"0/\d+", freq)):
                continue
            key = disease_id(row["databaseid"])
            if key:
                found[key].add((key, term, freq, row["reference"], row["diseasename"]))
    assert len(found) > 100, len(found)
    return found


def mondo_bridge(path):
    ids = defaultdict(set)
    for row in table(path, comments=True):
        if row["predicate_id"] != "skos:exactMatch" or row["subject_label"].startswith("obsolete "):
            continue
        first, second = [disease_id(row[column]) for column in ("subject_id", "object_id")]
        if first.startswith("MONDO:") and second.startswith("OMIM:"):
            ids[second].add(first)
    # Ambiguous equivalences cannot transfer hearing annotations to another disease.
    exact = {key: next(iter(values)) for key, values in ids.items() if len(values) == 1}
    assert len(exact) > 1000, len(exact)
    return exact


@lru_cache(maxsize=60000)
def match_hpo(condition_ids):
    sources, bridge_ids, matches = set(), set(), set()
    for token in condition_ids.split("|"):
        identifier = disease_id(token)
        if not identifier:
            continue
        direct = annotation.get(identifier)
        if direct:
            sources.add("hpo_direct_id")
            matches.update(direct)
        mondo = identifier if identifier.startswith("MONDO:") else exact_mondo.get(identifier)
        if mondo:
            additions = {entry for entry in annotation_via_mondo.get(mondo, ()) if entry[0] != identifier}
            if additions:
                sources.add("hpo_exact_mondo_omim")
                matches.update(additions)
                bridge_ids.add(mondo)
    return tuple(sorted(sources)), tuple(sorted(bridge_ids)), tuple(sorted(matches))


def summarise(records):
    classes = {r["status"] for r in records}
    positives = [r for r in records if r["status"] == "P_LP"]
    if "conflicting" in classes or ("P_LP" in classes and "B_LB" in classes):
        clinical = "conflicting"
    else:
        clinical = next((label for label in ("P_LP", "B_LB", "VUS") if label in classes), "unclassified")
    if clinical == "P_LP":
        review = next((tier for tier, matches in (
            ("expert_or_guideline", any(r["review_tier"] == "expert" for r in positives)),
            ("multi_submitter_concordant", any(r["review_tier"] == "multiple_submitters" for r in positives)),
            ("single_submitter_with_criteria", any(r["review_status"] == SINGLE_REVIEW for r in positives)),
        ) if matches), "other_review")
        group = "high_review_p_lp" if any(r["review_tier"] in HIGH_REVIEW for r in positives) else (
            "single_submitter_p_lp" if review == "single_submitter_with_criteria" else "other_p_lp")
    else:
        review = ""
        group = clinical
    return clinical, review, group


def load_clinical(folder):
    clinical = defaultdict(list)
    counts = Counter()
    for row in table(folder / "clinvar_disease_evidence.tsv.gz"):
        conditional, bridge_ids, matches = match_hpo(row["condition_id"])
        old = row["hearing_loss"] == "TRUE"
        matched = (*conditional, "legacy_hearing_name") if old else conditional
        if not matched:
            continue
        row.update(legacy_hearing_name=old, hearing_match_sources=join(matched),
                   hpo_disease_ids=join(entry[0] for entry in matches), mondo_bridge_ids=join(bridge_ids),
                   hpo_terms=join(entry[1] for entry in matches), hpo_frequencies=join(entry[2] for entry in matches),
                   hpo_references=join(entry[3] for entry in matches))
        clinical[row["variant_key"]].append(row)
        counts.update(matched)
    return clinical, counts


def select_variants(folder, clinical):
    variants = {}
    with gzip.open(folder / "allele_classification.tsv.gz", "rt", encoding="utf-8", newline="") as file:
        fields = next(file).rstrip("\r\n").split("\t")
        assert set(TECHNICAL) <= set(fields)
        for line in file:
            key = line.split("\t", 1)[0]
            if key not in clinical:
                continue
            records = clinical[key]
            current_class, review, group = summarise(records)
            _, _, old_group = summarise([row for row in records if row["legacy_hearing_name"]])
            old_high = old_group == "high_review_p_lp"
            record = dict(zip(fields, line.rstrip("\r\n").split("\t")))
            variants[key] = {field: record[field] for field in TECHNICAL}
            variants[key].update(
                hearing_class=current_class, hearing_review=review, evidence_group=group,
                baseline_high_review_p_lp=old_high,
                hearing_match_sources=join(source for row in records
                                           for source in row["hearing_match_sources"].split(" | ")),
                hearing_conditions=join(row["disease"] for row in records),
                hearing_rcvs=join(row["rcv"] for row in records),
                hearing_p_lp_rcvs=join(row["rcv"] for row in records if row["status"] == "P_LP"),
                **dict.fromkeys(TRACKING, 0))
    assert variants.keys() == clinical.keys(), folder
    return variants


def export_branch(folder, part, branch, variants):
    with gzip.open(folder / f"{branch}.tsv.gz", "rt", encoding="utf-8", newline="") as file:
        fields = next(file).rstrip("\r\n").split("\t")
        assert fields[0] == "variant_key" and {"region", "target_gene", "subtype"} <= set(fields)
        if branch == "joint_direct":
            assert {"p2g_region", "joint_priority", "direction"} <= set(fields)
        indices = [fields.index(column) if column in fields else None for column in LINK_COLUMNS]
        priority = fields.index("joint_priority") if branch == "joint_direct" else None

        def rows():
            for line in file:
                key = line.split("\t", 1)[0]
                rec = variants.get(key)
                if rec is None:
                    continue
                row = line.rstrip("\r\n").split("\t")
                assert len(row) == len(fields), (folder, branch, key)
                rec[branch + "_rows"] += 1
                if priority is not None and row[priority] == "TRUE":
                    rec["joint_priority_rows"] += 1
                yield (key, *(rec[c] for c in ANNOTATIONS), *(row[i] if i is not None else "" for i in indices))

        write_table(part / f"{branch}.tsv.gz", ["variant_key", *ANNOTATIONS, *LINK_COLUMNS], rows())


def chromosome_job(chrom):
    folder = SOURCE / chrom
    part = PARTS / chrom
    part.mkdir(parents=True, exist_ok=True)
    clinical, counts = load_clinical(folder)
    variants = select_variants(folder, clinical)
    for branch in BRANCHES:
        export_branch(folder, part, branch, variants)
    for key, row in variants.items():
        if row["joint_direct_rows"]:
            assert row["p2g_rows"] and row["scenicplus_direct_rows"], key
        assert row["joint_priority_rows"] <= row["joint_direct_rows"], key

    def disease_rows():
        for key, items in clinical.items():
            summary = variants[key]
            for r in items:
                yield (key, *(r[field] for field in EVIDENCE), r["legacy_hearing_name"], r["hearing_match_sources"],
                       r["hpo_disease_ids"], r["mondo_bridge_ids"], r["hpo_terms"], r["hpo_frequencies"], r["hpo_references"],
                       summary["evidence_group"], *(summary[field] for field in TECHNICAL))

    write_table(part / "variant_condition_evidence.tsv.gz", DISEASE_COLUMNS, disease_rows())
    print(f"{chrom}: {len(variants)} hearing-related alleles; "
          f"{sum(bool(row['p2g_rows'] or row['scenicplus_direct_rows']) for row in variants.values())} with a peak",
          flush=True)
    return variants, counts


def merge_parts(filename):
    temporary = OUT / (filename + ".part")
    with gzip.open(temporary, "wt", encoding="utf-8", newline="") as output:
        expected = None
        for chrom in CHROMS:
            with gzip.open(PARTS / chrom / filename, "rt", encoding="utf-8", newline="") as source:
                header = next(source)
                if expected is None:
                    expected = header
                    output.write(header)
                else:
                    assert expected == header, (chrom, filename)
                shutil.copyfileobj(source, output)
    temporary.replace(OUT / filename)


def write_summary(variants):
    high_before = {key for key, row in variants.items() if row["baseline_high_review_p_lp"]}
    high_after = {key for key, row in variants.items() if row["evidence_group"] == "high_review_p_lp"}
    baseline = {row["variant_key"] for row in table(SOURCE / "strict_known_high_review_alleles.tsv")}
    assert high_before == baseline and len(high_before) == 530
    previous_coding = Counter(variants[key]["coding_or_splice"] for key in high_before)
    assert previous_coding == {"coding": 458, "canonical_splice": 60, "splice_region": 9, "none_detected": 3}
    categories = {
        "baseline_high_review_previous_strict_noncoding": {key for key in high_before
                                                            if variants[key]["strict_noncoding"] == "TRUE"},
        "baseline_high_review_all_consequences": high_before,
        "updated_high_review_all_consequences": high_after,
        "added_high_review_after_disease_update": high_after - high_before,
        "baseline_high_review_reclassified_after_disease_update": high_before - high_after,
        "updated_single_submitter_p_lp": {key for key, row in variants.items()
                                          if row["evidence_group"] == "single_submitter_p_lp"},
        "updated_other_review_p_lp": {key for key, row in variants.items() if row["evidence_group"] == "other_p_lp"},
        "updated_all_p_lp": {key for key, row in variants.items() if row["hearing_class"] == "P_LP"},
        "updated_all_hearing_disease_classes": set(variants),
    }
    summary_fields = ("cohort", "alleles", "any_branch", *[name.replace("_rows", "_alleles") for name in TRACKING])
    summary, effects = [], []
    for cohort, ids in categories.items():
        group = [variants[key] for key in ids]
        result = (cohort, len(group), sum(bool(row["p2g_rows"] or row["scenicplus_direct_rows"]) for row in group),
                  *(sum(bool(row[col]) for row in group) for col in TRACKING))
        summary.append(result)
        for label in ("coding", "canonical_splice", "splice_region", "none_detected"):
            rows = [row for row in group if row["coding_or_splice"] == label]
            effects.append((cohort, label, len(rows),
                            sum(bool(row["p2g_rows"] or row["scenicplus_direct_rows"]) for row in rows),
                            *(sum(bool(row[col]) for row in rows) for col in TRACKING)))
    write_table(OUT / "cohort_summary.tsv", summary_fields, summary)
    write_table(OUT / "consequence_summary.tsv", ("cohort", "coding_or_splice", *summary_fields[1:]), effects)

    def ranked_keys():
        order = {"high_review_p_lp": 0, "single_submitter_p_lp": 1, "other_p_lp": 2}
        return sorted(variants, key=lambda key: (order.get(variants[key]["evidence_group"], 3),
                                                -bool(variants[key]["joint_priority_rows"]),
                                                -bool(variants[key]["p2g_rows"] and variants[key]["scenicplus_direct_rows"]), key))

    pos_fields = ("variant_key", *ANNOTATIONS, "p2g_hit", "scenicplus_direct_hit", "joint_direct_hit",
                  "joint_priority_hit", *TRACKING)

    def variant_rows(require_peak=False):
        for key in ranked_keys():
            v = variants[key]
            if require_peak and not (v["p2g_rows"] or v["scenicplus_direct_rows"]):
                continue
            yield (key, *(v[field] for field in ANNOTATIONS), *(bool(v[col]) for col in TRACKING), *(v[col] for col in TRACKING))

    write_table(OUT / "hearing_variant_summary.tsv.gz", pos_fields, variant_rows())
    write_table(OUT / "regulatory_candidate_variants.tsv", pos_fields, variant_rows(require_peak=True))
    print("\t".join(summary_fields))
    for row in summary:
        print("\t".join(map(str, row)))


def main():
    global annotation, exact_mondo, annotation_via_mondo
    terms, aliases = hearing_terms(REF / "hp.obo")
    annotation = hpo_annotations(REF / "phenotype.hpoa", terms, aliases)
    exact_mondo = mondo_bridge(REF / "mondo.sssom.tsv")
    annotation_via_mondo = defaultdict(set)
    for key, value in annotation.items():
        mondo = key if key.startswith("MONDO:") else exact_mondo.get(key)
        if mondo:
            annotation_via_mondo[mondo].update(value)
    print(f"HPO hearing terms: {len(terms)}; directly annotated diseases: {len(annotation)}; exact OMIM mappings: {len(exact_mondo)}")
    PARTS.mkdir(parents=True, exist_ok=True)
    with Pool(processes=6) as pool:
        results = pool.map(chromosome_job, CHROMS)
    variants, evidence_counts = {}, Counter()
    for calls, counts in results:
        assert not (variants.keys() & calls.keys())
        variants.update(calls)
        evidence_counts.update(counts)
    for name in ("variant_condition_evidence.tsv.gz", *(f"{branch}.tsv.gz" for branch in BRANCHES)):
        merge_parts(name)
    write_summary(variants)
    write_table(OUT / "disease_mapping_summary.tsv", ("match_source", "rcv_variant_condition_rows"),
                [(source, evidence_counts[source]) for source in SOURCES])
    print("All chromosome outputs and baseline counts verified.")


if __name__ == "__main__":
    main()
