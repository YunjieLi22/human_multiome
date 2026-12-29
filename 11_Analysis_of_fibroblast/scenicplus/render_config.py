# Mesenchymal analysis | Resolve the working directory in the combined SCENIC+ workflow template.
# Replace the working root in the SCENIC+ configuration template.
import argparse
from pathlib import Path

parser = argparse.ArgumentParser()
parser.add_argument("--root", required=True, help="SCENIC working directory")
parser.add_argument("--output", required=True)
args = parser.parse_args()
template = Path(__file__).with_name("config.template.yaml").read_text()
Path(args.output).write_text(template.replace("SCENIC_ROOT", str(Path(args.root).resolve())))
