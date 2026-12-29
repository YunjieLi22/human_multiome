# Hair cell pseudotime | Extract fragments matching lineage barcodes and reference contigs for Signac.
"""Extract five-column fragments for paired cells and report sample coverage."""

import os
import csv
import gzip
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

TRAJECTORY = Path("shared_data/targets.csv")
FRAGMENTS = Path(os.environ["COCHLEA_FRAGMENTS"])
REFERENCE = Path(os.environ["COCHLEA_FASTA_FAI"])
WORK = Path(".work/fragments")


def collect(args):
    sample, wanted, lengths = args
    path = FRAGMENTS / (sample + "_renamed.tsv.gz")
    if not path.is_file() or not Path(str(path) + ".tbi").is_file():
        raise FileNotFoundError(path)
    seen = set()
    contigs = set()
    five, six = 0, 0
    temporary = WORK / (sample + ".tmp")
    with gzip.open(path, "rb") as source, temporary.open("wb") as target:
        for line in source:
            if line.startswith(b"#"):
                continue
            fields = line.rstrip(b"\r\n").split(b"\t", 5)
            if len(fields) < 5:
                raise ValueError(f"{sample} malformed record: {line[:100]!r}")
            barcode = fields[3]
            if barcode not in wanted:
                continue
            chrom, start, end = fields[:3]
            if chrom not in lengths or not (0 <= int(start) < int(end) <= lengths[chrom]):
                raise ValueError(f"{sample} coordinates outside ARC GRCh38 index: {line[:100]!r}")
            target.write(b"\t".join(fields[:5]) + b"\n")
            seen.add(barcode)
            contigs.add(chrom.decode())
            five += len(fields) == 5
            six += len(fields) == 6
    temporary.replace(WORK / (sample + ".tsv"))
    missing = sorted(wanted - seen)
    print(f"{sample}: {len(seen)}/{len(wanted)} cells; {five + six:,} fragments", flush=True)
    return {
        "sample": sample, "expected_cells": len(wanted), "matched_cells": len(seen),
        "input_five_column_rows": five, "input_six_column_rows": six,
        "reference": "Cell Ranger ARC GRCh38-2020-A (coordinates checked)",
        "fragment_contigs": ";".join(sorted(contigs)),
        "missing_barcodes": ";".join(barcode.decode() for barcode in missing),
    }


def main():
    lengths = {row[0]: int(row[1]) for row in (line.split() for line in REFERENCE.open("rb"))}
    samples = {}
    with TRAJECTORY.open(newline="") as handle:
        for row in csv.DictReader(handle):
            sample = row["orig.ident"]
            cell = row["cell_barcode"]
            if not cell.startswith(sample + "#"):
                raise ValueError(f"Barcode/sample mismatch: {cell}")
            samples.setdefault(sample, set()).add(cell.encode())
    if len(samples) != 19 or sum(map(len, samples.values())) != 5303:
        raise ValueError("Unexpected sample or cell count in trajectory input")
    WORK.mkdir(parents=True, exist_ok=True)
    with ProcessPoolExecutor(max_workers=5) as pool:
        rows = list(pool.map(collect, [(name, cells, lengths) for name, cells in sorted(samples.items())]))
    with Path("qc/fragment_validation.csv").open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)
    if any(row["missing_barcodes"] for row in rows):
        raise ValueError("See qc/fragment_validation.csv for missing barcodes")


if __name__ == "__main__":
    main()
