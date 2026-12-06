import re
import time
import requests
import pandas as pd

INPUT_FILE = "list_bw.txt"
OUTPUT_FILE = "ATAC_bigwig_metadata_annotated.csv"


# -----------------------------
# Basic helpers
# -----------------------------


def normalize_filename(name: str) -> str:
    return re.sub(r"\.(bw|bigwig|bigWig)$", "", name, flags=re.IGNORECASE)


def extract_primary_accession(base: str):
    m = re.match(r"^(SRX\d+|ERX\d+|GSM\d+|PRJNA\d+)", base)
    return m.group(1) if m else None


def infer_geo_series(text: str):
    if not text:
        return None
    m = re.search(r"(GSE\d+)", text)
    return m.group(1) if m else None


def infer_bioproject(text: str):
    if not text:
        return None
    m = re.search(r"(PRJNA\d+)", text)
    return m.group(1) if m else None


# -----------------------------
# ENA query
# -----------------------------


def ena_fetch(accession: str):
    fields = ",".join(
        [
            "study_accession",
            "secondary_study_accession",
            "sample_accession",
            "secondary_sample_accession",
            "experiment_accession",
            "run_accession",
            "scientific_name",
            "library_strategy",
            "library_source",
            "library_selection",
            "library_layout",
            "instrument_platform",
            "instrument_model",
            "study_title",
            "experiment_title",
            "sample_title",
            "center_name",
        ]
    )

    url = (
        "https://www.ebi.ac.uk/ena/portal/api/filereport"
        f"?accession={accession}&result=read_run&fields={fields}&format=json"
    )

    r = requests.get(url, timeout=30)
    r.raise_for_status()
    data = r.json()

    if not data:
        return {}

    row = data[0]

    return {
        "study_accession": row.get("study_accession")
        or row.get("secondary_study_accession"),
        "sample_accession": row.get("sample_accession")
        or row.get("secondary_sample_accession"),
        "experiment_accession": row.get("experiment_accession"),
        "run_accession": row.get("run_accession"),
        "organism": row.get("scientific_name"),
        "assay": row.get("library_strategy"),
        "library_source": row.get("library_source"),
        "library_selection": row.get("library_selection"),
        "library_layout": row.get("library_layout"),
        "instrument_platform": row.get("instrument_platform"),
        "instrument_model": row.get("instrument_model"),
        "study_title": row.get("study_title"),
        "experiment_title": row.get("experiment_title"),
        "sample_title": row.get("sample_title"),
        "center_name": row.get("center_name"),
        "source_database": "ENA",
    }


# -----------------------------
# Classification from text
# -----------------------------


def classify_cell_state(text: str):
    t = text.lower()

    # more specific first
    if "episc" in t or "primed" in t:
        return "epiSC"

    if "epilc" in t or "epiblast-like" in t:
        return "epiLC"

    if (
        re.search(r"\bformative\b", t)
        or re.search(r"\bfs\b", t)
        or re.search(r"\bftw\b", t)
    ):
        return "formative"

    if "esc" in t or "naive" in t or re.search(r"\b2i\b", t):
        return "ESC"

    if "mesoderm" in t or "gastr" in t or "nmp" in t:
        return "differentiating_or_gastrulation_like"

    return None


def classify_genotype_class(text: str):
    t = text.lower()

    if any(x in t for x in ["_ko", " ko", "knockout", "-/-", "null", "dnmt_ko"]):
        return "KO"

    if any(x in t for x in ["oe", "overexpression", "dox", "induced", "tet-on"]):
        return "OE_or_induced"

    if any(
        x in t for x in ["chir", "bmp", "fgf", "activin", "wnt", "pd03", "pd0325901"]
    ):
        return "chemical_perturbation"

    return "WT_or_unspecified"


def classify_perturbation(text: str):
    t = text.lower()
    hits = []

    patterns = {
        "CHIR": r"chir",
        "BMP": r"\bbmp\b|\bbmp4\b",
        "FGF": r"\bfgf\b|\bfgf2\b",
        "ACTIVIN": r"activin",
        "WNT": r"\bwnt\b|\bwnt3a\b",
        "PD03": r"pd03|pd0325901",
        "DNMT_KO": r"dnmt[_ -]?ko",
        "day1": r"\bd1\b|\bday1\b",
        "day2": r"\bd2\b|\bday2\b",
        "day3": r"\bd3\b|\bday3\b",
        "rep1": r"\brep1\b",
        "rep2": r"\brep2\b",
        "rep3": r"\brep3\b",
    }

    for label, pat in patterns.items():
        if re.search(pat, t):
            hits.append(label)

    return ";".join(hits) if hits else None


def infer_genome_build(text: str):
    t = text.lower()
    if "mm10" in t or "grcm38" in t:
        return "mm10/GRCm38"
    if "mm39" in t or "grcm39" in t:
        return "mm39/GRCm39"
    if "mm9" in t or "ncbi37" in t:
        return "mm9/NCBI37"
    return None


# -----------------------------
# Reference inference
# -----------------------------


def infer_reference_and_year(
    text: str, study_accession: str = None, geo_series: str = None
):
    """
    Lightweight inference only.
    No manual per-sample overrides.
    """
    blob = " ".join(
        [str(text or ""), str(study_accession or ""), str(geo_series or "")]
    ).lower()

    if "gse155058" in blob:
        return ("Bleckwehl et al.", "2021")

    if "gse131556" in blob:
        return ("Kinoshita et al.", "2021")

    if "prjna856446" in blob:
        return (None, None)

    return (None, None)


# -----------------------------
# Optional parsing of custom unresolved filenames
# -----------------------------


def annotate_from_filename_only(base: str):
    """
    For custom names that ENA cannot resolve, infer what we can from the filename itself.
    """
    text = base.replace("_", " ")
    return {
        "cell_state": classify_cell_state(text),
        "genotype_class": classify_genotype_class(text),
        "perturbation": classify_perturbation(text),
        "geo_series": infer_geo_series(text),
        "bioproject": infer_bioproject(text),
        "genome_build": infer_genome_build(text),
    }


# -----------------------------
# Main
# -----------------------------


def main():
    with open(INPUT_FILE) as f:
        raw_files = [x.strip() for x in f if x.strip()]

    records = []

    for i, raw_name in enumerate(raw_files, start=1):
        print(f"[{i}/{len(raw_files)}] Processing {raw_name}")

        base = normalize_filename(raw_name)
        accession = extract_primary_accession(base)

        rec = {
            "filename": raw_name,
            "basename": base,
            "primary_accession": accession,
            "study_accession": None,
            "geo_series": None,
            "bioproject": None,
            "reference": None,
            "year": None,
            "organism": None,
            "genome_build": None,
            "assay": None,
            "library_source": None,
            "library_selection": None,
            "library_layout": None,
            "instrument_platform": None,
            "instrument_model": None,
            "study_title": None,
            "experiment_title": None,
            "sample_title": None,
            "sample_accession": None,
            "run_accession": None,
            "center_name": None,
            "cell_state": None,
            "genotype_class": None,
            "perturbation": None,
            "source_database": None,
            "query_status": None,
            "query_error": None,
        }

        # query only if it looks like SRX/ERX
        try:
            if accession and re.match(r"^(SRX|ERX)\d+$", accession):
                fetched = ena_fetch(accession)
                if fetched:
                    rec.update(fetched)
                    rec["query_status"] = "ok"
                else:
                    rec["query_status"] = "not_found"
            else:
                rec["query_status"] = "not_ena_accession"

        except Exception as e:
            rec["query_status"] = "error"
            rec["query_error"] = str(e)

        # build text blob from all available metadata
        text_blob = " ".join(
            str(x)
            for x in [
                rec.get("study_title"),
                rec.get("experiment_title"),
                rec.get("sample_title"),
                base,
            ]
            if x
        )

        # infer extra fields
        rec["geo_series"] = rec["geo_series"] or infer_geo_series(text_blob)
        rec["bioproject"] = rec["bioproject"] or infer_bioproject(text_blob)

        rec["cell_state"] = classify_cell_state(text_blob)
        rec["genotype_class"] = classify_genotype_class(text_blob)
        rec["perturbation"] = classify_perturbation(text_blob)
        rec["genome_build"] = infer_genome_build(text_blob)

        ref, year = infer_reference_and_year(
            text_blob,
            study_accession=rec.get("study_accession"),
            geo_series=rec.get("geo_series"),
        )
        rec["reference"] = ref
        rec["year"] = year

        # if unresolved custom name, still annotate from filename
        if rec["query_status"] != "ok":
            fallback = annotate_from_filename_only(base)
            for k, v in fallback.items():
                if rec.get(k) is None:
                    rec[k] = v

            # if this is a custom PRJNA name, preserve it explicitly
            if accession and accession.startswith("PRJNA"):
                rec["bioproject"] = accession

        records.append(rec)
        time.sleep(0.2)

    df = pd.DataFrame(records)

    desired_cols = [
        "filename",
        "basename",
        "primary_accession",
        "study_accession",
        "geo_series",
        "bioproject",
        "reference",
        "year",
        "organism",
        "genome_build",
        "assay",
        "library_source",
        "library_selection",
        "library_layout",
        "i\nstrument_platform",
        "instrument_model",
        "study_title",
        "experiment_title",
        "sample_title",
        "sample_accession",
        "run_accession",
        "center_name",
        "cell_state",
        "genotype_class",
        "perturbation",
        "source_database",
        "query_status",
        "query_error",
    ]
    df = df[desired_cols]

    df.to_csv(OUTPUT_FILE, index=False)
    print(f"Done. Wrote {OUTPUT_FILE}")


if __name__ == "__main__":
    main()
