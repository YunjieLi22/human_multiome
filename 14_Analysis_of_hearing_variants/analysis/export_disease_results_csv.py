# Hearing-associated variants | Convert disease evidence tables to CSV while preserving source rows.
"""Export disease evidence and pathogenic or likely pathogenic variants as CSV."""
import csv
import gzip
from itertools import zip_longest
from pathlib import Path

ROOT = Path("results/disease_supported")
CSV_DIR = ROOT / "csv"


def tsv_rows(path):
    opener = gzip.open if path.name.endswith(".gz") else open
    with opener(path, "rt", encoding="utf-8", newline="") as file:
        yield from csv.reader(file, delimiter="\t", strict=True)


def p_lp_rows(path):
    rows = tsv_rows(path)
    header = next(rows)
    classification = header.index("hearing_class")
    yield header
    yield from (row for row in rows if row[classification] == "P_LP")


def convert(target, read_rows):
    temporary = target.with_name("." + target.name + ".part")
    try:
        with temporary.open("w", encoding="utf-8-sig", newline="") as file:
            writer = csv.writer(file)
            writer.writerows(read_rows())
        count = 0
        with temporary.open("r", encoding="utf-8-sig", newline="") as file:
            for source_row, csv_row in zip_longest(read_rows(), csv.reader(file, strict=True)):
                assert source_row == csv_row, (target.name, count + 1)
                count += 1
        assert count >= 1, target.name
        temporary.replace(target)
        print(f"{target.name}\t{count - 1}", flush=True)
        return count - 1
    finally:
        temporary.unlink(missing_ok=True)


def main():
    if not (ROOT / "p2g.tsv.gz").is_file():
        raise FileNotFoundError("Run update_disease_supported.py before exporting P2G links")
    CSV_DIR.mkdir(exist_ok=True)
    print("file\tdata_rows")
    row_counts = {}
    for source in sorted(ROOT.iterdir()):
        if not source.is_file() or not source.name.endswith((".tsv", ".tsv.gz")):
            continue
        target = CSV_DIR / (source.name.removesuffix(".gz").removesuffix(".tsv") + ".csv")
        row_counts[target.name] = convert(target, lambda source=source: tsv_rows(source))
    all_candidates = ROOT / "regulatory_candidate_variants.tsv"
    row_counts["p_lp_regulatory_candidates.csv"] = convert(
        CSV_DIR / "p_lp_regulatory_candidates.csv", lambda: p_lp_rows(all_candidates))
    print(f"Verified {len(row_counts)} CSV files row by row.")


if __name__ == "__main__":
    main()
