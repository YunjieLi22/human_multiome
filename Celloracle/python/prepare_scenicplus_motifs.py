# CellOracle | Prepare the motif library and TF mappings needed to scan accessible peaks.
# Prepare individual SCENIC+ public PWMs and TF annotations.
from pathlib import Path
import hashlib
import io
import json
import urllib.request
import zipfile
import pandas as pd
from gimmemotifs.motif import read_motifs, DIRECT_NAME, INDIRECT_NAME

root = Path("reference/scenicplus_v10")
root.mkdir(parents=True, exist_ok=True)
base_url = "https://resources.aertslab.org/cistarget/motif_collections/v10nr_clust_public/"
resources = {
    "v10nr_clust_public.zip": base_url + "v10nr_clust_public.zip",
    "motifs-v10-nr.hgnc-m0.00001-o0.0.tbl": base_url + "snapshots/motifs-v10-nr.hgnc-m0.00001-o0.0.tbl",
}
for name, url in resources.items():
    target = root / name
    if not target.exists():
        temporary = target.with_suffix(target.suffix + ".download")
        print("Downloading", url, flush=True)
        urllib.request.urlretrieve(url, temporary)
        temporary.replace(target)
ann = pd.read_csv(root / "motifs-v10-nr.hgnc-m0.00001-o0.0.tbl", sep="\t")
direct = ann.description.eq("gene is directly annotated")
orthology = ann.motif_similarity_qvalue.eq(0) & ann.orthologous_gene_name.notna() & ann.orthologous_identity.gt(0)
ann = ann.loc[direct | orthology].copy()
ann["evidence"] = ["direct" if d else "orthology" for d in direct[ann.index]]
# The annotation's first column contains cluster IDs, even in the snapshot.
# Original PWM headers instead use source_name__motif_name.
ann["original_motif_id"] = ann.source_name + "__" + ann.motif_name
ann.to_csv(root / "human_direct_orthology_annotations.tsv", sep="\t", index=False)
by_motif = {mid: frame for mid, frame in ann.groupby("original_motif_id", sort=False)}
motifs = {}
with zipfile.ZipFile(root / "v10nr_clust_public.zip") as archive:
    for name in archive.namelist():
        if not name.endswith(".cb"):
            continue
        parsed = read_motifs(io.StringIO(archive.read(name).decode("utf-8")), fmt="pfm")
        for motif in parsed:
            if motif.id not in by_motif or motif.id in motifs:
                continue
            frame = by_motif[motif.id]
            motif.factors = {
                DIRECT_NAME: sorted(set(frame.loc[frame.evidence.eq("direct"), "gene_name"])),
                INDIRECT_NAME: sorted(set(frame.loc[frame.evidence.eq("orthology"), "gene_name"])),
            }
            motifs[motif.id] = motif
assert motifs, "No original public PWM IDs matched the annotation"
rows = []
with open(root / "human_motifs.pfm", "w") as output:
    for mid, motif in sorted(motifs.items()):
        output.write(motif.to_pfm() + "\n")
        for kind, factors in motif.factors.items():
            rows.extend({"motif_id": mid, "TF": tf, "evidence": kind} for tf in factors)
factors = pd.DataFrame(rows).drop_duplicates()
factors.to_csv(root / "human_motif_factors.tsv", sep="\t", index=False)
names_file = Path("qc/figure_tf_coverage/figure_tf_names.txt")
names = names_file.read_text().split() if names_file.exists() else []
coverage = pd.DataFrame({"TF": names})
coverage["public_PWM_count"] = [factors.loc[factors.TF.eq(tf), "motif_id"].nunique() for tf in names]
coverage.to_csv(root / "figure_TF_public_PWM_coverage.csv", index=False)
checksums = {name: hashlib.sha256((root / name).read_bytes()).hexdigest() for name in resources}
summary = {"collection": "SCENIC+ v10nr_clust_public", "PWM_unit": "original individual PWM, not cluster consensus",
           "annotation": "paired human snapshot, original IDs reconstructed as source_name__motif_name", "evidence": "direct and orthology, no motif-similarity transfer",
           "n_motifs": len(motifs), "n_TFs": factors.TF.nunique(), "sources": resources, "sha256": checksums}
(root / "manifest.json").write_text(json.dumps(summary, indent=2))
print(json.dumps(summary, indent=2), flush=True)
print(coverage.to_string(index=False), flush=True)
