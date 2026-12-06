import pandas as pd
import re

INPUT_FILE = "ATAC_bigwig_metadata_annotated.csv"
OUTPUT_FILE = "ATAC_bigwig_metadata_classified.csv"


def classify_cell_state(text):

    t = text.lower()

    if "epilc" in t or "epiblast-like" in t:
        return "EpiLC"

    if "episc" in t or "mepisc" in t:
        return "EpiSC"

    if "formative" in t or "ftw" in t:
        return "Formative"

    if "esc" in t or "mesc" in t:
        return "ESC"

    if "nmp" in t:
        return "NMP"

    if "presomitic" in t or "psm" in t:
        return "Presomitic_mesoderm"

    if "mesoderm" in t:
        return "Mesoderm"

    if "definitive endoderm" in t or "endo" in t:
        return "Endoderm"

    if "cm" in t or "cardiomyocyte" in t:
        return "Cardiomyocyte"

    return "Unknown"


def classify_genotype(text):

    t = text.lower()

    if "dko" in t or "double-knockout" in t:
        return "DKO"

    if re.search(r"\bko\b", t) or "knockout" in t or "null" in t:
        return "KO"

    if "mut" in t:
        return "Mutant"

    if "oe" in t or "overexpression" in t:
        return "OE"

    if "wild-type" in t or "wildtype" in t or "wt" in t:
        return "WT"

    return "WT"


def classify_perturbation(text):

    t = text.lower()

    hits = []

    chemicals = {
        "CHIR": "chir",
        "BMP4": "bmp4",
        "BMP": "bmp",
        "FGF": "fgf",
        "VEGF": "vegf",
        "IL3": "il3",
        "IL6": "il6",
        "DMSO": "dmso",
        "dTAG": "dtag",
    }

    for name, pattern in chemicals.items():
        if pattern in t:
            hits.append(name)

    genes = [
        "pbx1",
        "pbx2",
        "msgn1",
        "sox2",
        "otx2",
        "dnmt",
        "tet",
        "mettl3",
        "srf",
        "tasor",
        "smad",
        "brm",
        "atg7",
        "mixl1",
        "eomes",
        "grhl2",
    ]

    for g in genes:
        if g in t:
            hits.append(g.upper())

    day = re.search(r"d(\d+)", t)
    if day:
        hits.append("D" + day.group(1))

    rep = re.search(r"rep(\d+)", t)
    if rep:
        hits.append("rep" + rep.group(1))

    return ";".join(hits)


df = pd.read_csv(INPUT_FILE)

cell_states = []
genotypes = []
perturbations = []

for exp in df["experiment_title"].fillna(""):

    cell_states.append(classify_cell_state(exp))
    genotypes.append(classify_genotype(exp))
    perturbations.append(classify_perturbation(exp))

df["cell_state"] = cell_states
df["genotype"] = genotypes
df["perturbation"] = perturbations

df.to_csv(OUTPUT_FILE, index=False)

print("Classification complete")
print("Output written to:", OUTPUT_FILE)
