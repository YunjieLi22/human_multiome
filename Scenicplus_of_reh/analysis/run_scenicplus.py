"""Initialize a separate SCENIC+ workflow for each dataset and run Snakemake."""
import argparse
import json
from pathlib import Path
import subprocess
import yaml


def configure(folder, args):
    cfg = yaml.safe_load(Path("config/scenicplus.yaml").read_text())
    inputs = dict(cisTopic_obj_fname=folder / "cisTopicObject.pkl",
                  GEX_anndata_fname=folder / "rna_log.h5ad",
                  region_set_folder=folder / "region_sets",
                  ctx_db_fname=args.ctx, dem_db_fname=args.dem,
                  path_to_motif_annotations=args.annotations)
    for key, path in inputs.items():
        cfg["input_data"][key] = str(path.resolve(strict=True))
    for group in ("Topics_otsu", "Topics_top_3k", "DARs_cell_type"):
        if not any((inputs["region_set_folder"] / group).glob("*.bed")):
            raise ValueError(f"No BED files for {group}")
    tmp = folder / "tmp"
    tmp.mkdir(exist_ok=True)
    cfg["params_general"].update(temp_dir=str(tmp), n_cpu=args.cores)
    return cfg


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("dataset", choices=json.loads(Path("config/datasets.json").read_text()))
    for flag in ("ctx", "dem", "annotations"):
        parser.add_argument("--" + flag, type=Path, required=True)
    parser.add_argument("--cores", type=int, default=40)
    parser.add_argument("--dry-run", action="store_true")
    args = parser.parse_args()
    folder = Path("work", args.dataset).resolve()
    cfg = configure(folder, args)
    pipeline = folder / "scplus_pipeline"
    if not pipeline.exists():
        subprocess.run(["scenicplus", "init_snakemake", "--out_dir", str(pipeline)], check=True)
    run = pipeline / "Snakemake"
    config = run / "config" / "resolved.yaml"
    config.write_text(yaml.safe_dump(cfg, sort_keys=False))
    command = ["snakemake", "--cores", str(args.cores), "--configfile", str(config)]
    if args.dry_run:
        command.append("--dry-run")
    subprocess.run(command, cwd=run, check=True)
    if not args.dry_run and not (run / "scplusmdata.h5mu").is_file():
        raise FileNotFoundError("Check the output names in the installed SCENIC+ Snakefile.")


if __name__ == "__main__":
    main()
