"""Upload the EpiLineagePriming dataset and browser to Hugging Face.

Before running, once:
    pip install -U huggingface_hub
    hf auth login            # paste a token with write access (huggingface.co/settings/tokens)

Expects, next to this script, `dataset/` (dataset card + browser_data/ from steps 01-02) and
`space/` (the contents of browser/ with SPACE_README.md renamed README.md), and the processed
objects and bigWigs in ../figshare/snATACseq/. Then:
    python 03_upload_to_huggingface.py
"""
from pathlib import Path
from huggingface_hub import HfApi

USER = "MiquelSendra"
REPO = f"{USER}/EpiLineagePriming"
HERE = Path(__file__).resolve().parent
FIGSHARE = HERE.parent / "figshare" / "snATACseq"     # processed objects and bigWigs
UPLOAD_OBJECTS = True                                  # set False to skip the 3.6 GB of objects

api = HfApi()

# 1. dataset: browser files, card, bigWigs and (optionally) the processed objects
api.create_repo(REPO, repo_type="dataset", exist_ok=True)
api.upload_folder(repo_id=REPO, repo_type="dataset", folder_path=HERE / "dataset",
                  commit_message="Browser data and dataset card")
for k in range(5):
    f = FIGSHARE / f"E6.5_scATAC_C{k}.bw"
    api.upload_file(repo_id=REPO, repo_type="dataset", path_or_fileobj=f,
                    path_in_repo=f"bigwig/{f.name}", commit_message=f"Add {f.name}")
if UPLOAD_OBJECTS:
    for name in ["E6.5_scATAC.embryo.All.seurat.rds", "E6.5_scATAC.embryo.Epiblast.seurat.rds",
                 "E6.5_snATACseq_fragments.tsv.gz", "E6.5_snATACseq_fragments.tsv.gz.tbi"]:
        api.upload_file(repo_id=REPO, repo_type="dataset", path_or_fileobj=FIGSHARE / name,
                        path_in_repo=f"objects/{name}", commit_message=f"Add {name}")

# 2. space: the static browser
api.create_repo(REPO, repo_type="space", space_sdk="static", exist_ok=True)
api.upload_folder(repo_id=REPO, repo_type="space", folder_path=HERE / "space",
                  commit_message="Data browser")

print(f"Dataset: https://huggingface.co/datasets/{REPO}")
print(f"Browser: https://huggingface.co/spaces/{REPO}")
