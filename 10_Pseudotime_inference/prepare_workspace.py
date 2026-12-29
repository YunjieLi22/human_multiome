# Hair cell pseudotime | Stage input tables and code in a separate working directory for reproduction.
# Copy the organized code and required cached inputs to a new work directory.
import argparse
from pathlib import Path
import shutil

parser = argparse.ArgumentParser()
parser.add_argument("--source", required=True, help="Original fina directory")
parser.add_argument("--workspace", required=True, help="New, empty work directory")
args = parser.parse_args()
source = Path(args.source).resolve()
workspace = Path(args.workspace).resolve()
code = Path(__file__).resolve().parent
if workspace.exists() and any(workspace.iterdir()):
    raise ValueError("Workspace must be empty")
if workspace == code or code in workspace.parents or workspace == source or source in workspace.parents:
    raise ValueError("Workspace must be outside the code and source directories")
shutil.copytree(code, workspace, dirs_exist_ok=True)
shutil.copytree(source / "shared_data", workspace / "shared_data",
                dirs_exist_ok=True, ignore=shutil.ignore_patterns("*.R", "*.sh"))
for folder in source.rglob("plot_data"):
    relative = folder.relative_to(source)
    if relative.parts[0] not in {"01_CCA", "02_SCORPIUS", "03_RNA_GAS",
                                 "04_RNA_GAS_Motif", "05_TF_curves", "07_select"}:
        continue
    target = workspace / relative
    target.mkdir(parents=True, exist_ok=True)
    for item in folder.iterdir():
        if item.is_file() and item.suffix.lower() in {".csv", ".txt", ".rds"}:
            shutil.copy2(item, target / item.name)
for folder in ["logs", "qc", "06_Final_figures/IHC", "06_Final_figures/OHC"]:
    (workspace / folder).mkdir(parents=True, exist_ok=True)
