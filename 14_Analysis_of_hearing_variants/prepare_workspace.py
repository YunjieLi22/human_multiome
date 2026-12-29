# Hearing-associated variants | Stage input tables and code in a separate working directory for reproduction.
# Create an independent workspace using the finalized inputs and organized code.
import argparse
from pathlib import Path
import shutil

parser = argparse.ArgumentParser()
parser.add_argument("--source", required=True, help="Input project containing data, fina and result_new")
parser.add_argument("--workspace", required=True, help="New empty directory")
args = parser.parse_args()
source = Path(args.source).resolve()
workspace = Path(args.workspace).resolve()
code = Path(__file__).resolve().parent
if workspace.exists() and any(workspace.iterdir()):
    raise ValueError("Workspace must be empty")
if workspace == code or code in workspace.parents or workspace == source or source in workspace.parents:
    raise ValueError("Workspace must be outside the code and source directories")
target = workspace / "fina"
shutil.copytree(code, target)
original = source / "fina"
for folder in ["data", "data_select", "batplot", "heatmap/data", "grn_plot/tables",
               "ccre/data"]:
    src = original / folder
    if src.is_dir():
        shutil.copytree(src, target / folder, dirs_exist_ok=True)
# Link read-only source inputs without copying the original scripts.
src = source / "data"
if src.exists():
    (workspace / "data").symlink_to(src, target_is_directory=True)
inputs = workspace / "inputs"
inputs.mkdir()
for name in ["results", "gencode.gtf.gz"]:
    src = source / "result_new" / name
    if src.exists():
        (inputs / name).symlink_to(src, target_is_directory=src.is_dir())
for folder in ["heatmap/logs", "grn_plot/logs", "ccre/tmp", "ccre/logs", "ccre/figures"]:
    (target / folder).mkdir(parents=True, exist_ok=True)
print(target)
