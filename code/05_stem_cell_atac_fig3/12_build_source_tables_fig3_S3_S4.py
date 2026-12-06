from __future__ import annotations
import os
ROOT = os.environ.get("EPIPRIME_ROOT", os.getcwd())  # data root (see README)
import csv
import math
import shutil
import zipfile
from collections import defaultdict
from pathlib import Path
from xml.sax.saxutils import escape

ROOT = Path(ROOT)
MANIFEST = ROOT / 'results' / 'supplementary_data_manifest_fig3_S3_S4.csv'
OUTDIR = ROOT / 'supplementary_data_fig3_S3_S4'
ZIPPATH = ROOT / 'supplementary_data_fig3_S3_S4.zip'
OFFSET = 2  # Supplementary data 1-2 already used in earlier sections.

TAB_NAMES = {
    'steady_state_covprofiles_C2C3C4.csv': 'coverage_profiles',
    'steady_state_covprofiles_C2C3C4_sample_level.csv': 'sample_level',
    'steady_state_covprofiles_C2C3C4_swarm_input.csv': 'swarm_input',
    'steady_state_covprofiles_C2C3C4_kw_stats.csv': 'kw_stats',
    'steady_state_covprofiles_C2C3C4_pairwise_stats_linear_micropeak.csv': 'pairwise_linear',
    'steady_state_covprofiles_C2C3C4_pairwise_stats_pctdiff.csv': 'pairwise_pctdiff',
    'steady_WT_PCA_C2_coords.csv': 'PCA_C2',
    'steady_WT_PCA_C3_coords.csv': 'PCA_C3',
    'steady_WT_PCA_C4_coords.csv': 'PCA_C4',
    'steady_WT_PCA_all_markers_coords.csv': 'PCA_all_markers',
    'selected_C3_loci.csv': 'selected_loci',
    'selected_C3_loci_directionality.csv': 'locus_directionality',
    'selected_gene_montage_manifest.csv': 'browser_manifest',
    'selected_genes_Nfatc1_Notch1_Mesp1.csv': 'selected_genes_summary',
    'PRJNA926890_covprofiles_C2C3C4_pairwise_stats_log_micropeak.csv': 'pairwise_log',
    'PRJNA926890_covprofiles_C2C3C4_pairwise_stats_linear_micropeak.csv': 'pairwise_linear',
    'PRJNA926890_key_gene_peak_effects_log_micropeak.csv': 'key_genes_log',
    'PRJNA926890_key_gene_peak_effects_linear_micropeak.csv': 'key_genes_linear',
    'PRJNA926890_all_peak_effects_log_micropeak.csv': 'all_peaks_log',
    'PRJNA926890_all_peak_effects_linear_micropeak.csv': 'all_peaks_linear',
    'sample_annotation.csv': 'sample_annotation',
    'cm_equivalent_axis_mapping.csv': 'axis_mapping',
    'stage_level_global_scores.csv': 'stage_global_scores',
    'c3_subset_stage_scores.csv': 'stage_subset_scores',
    'sample_level_global_scores.csv': 'sample_global_scores',
    'c3_subset_sample_scores.csv': 'sample_subset_scores',
    'ec_core_c3_peak_regions.csv': 'EC_peak_set',
    'mesoderm_core_c3_peak_regions.csv': 'mesoderm_peak_set',
    'ec_related_c3_peak_region_trajectories.csv': 'EC_region_trajectories',
    'mesoderm_related_c3_peak_region_trajectories.csv': 'mesoderm_region_traj',
    'psm_sample_annotation.csv': 'PSM_sample_annotation',
    'psm_global_c3_scores.csv': 'PSM_global_scores',
    'psm_peak_group_scores.csv': 'PSM_peak_group_scores',
    'extra_candidate_sample_annotation.csv': 'candidate_annotation',
    'extra_candidate_peak_group_scores.csv': 'candidate_scores',
    'extra_candidate_condition_stats_all_c3.csv': 'stats_all_C3',
    'extra_candidate_condition_stats_ec_related.csv': 'stats_EC_related',
    'extra_candidate_condition_stats_mesoderm_related.csv': 'stats_mesoderm',
}

PACKAGE_DESCRIPTIONS = {
    'SD1': 'Steady-state epiblast ATAC-seq meta-analysis tables, including aggregate profiles, per-sample values and statistics.',
    'SD2': 'PCA coordinates for steady-state WT ATAC-seq samples.',
    'SD3': 'Selected browser-locus source tables for the C3-linked loci highlighted in the manuscript.',
    'SD4': 'PRJNA926890 mutant accessibility statistics, including aggregate, key-gene and all-peak effects.',
    'SD5': 'Matched cardiomyocyte and hematoendothelial trajectory source data, including sample annotation, axis mapping and replicate-level scores.',
    'SD6': 'Definition of EC-related and mesoderm-related C3 peak sets and selected peak-level matched trajectory values.',
    'SD7': 'EpiSC-to-presomitic mesoderm progression source data.',
    'SD8': 'BRM/BMP4 cardiac progenitor and cytokine-treated endothelial progenitor source data, including stage-wise statistics.',
}

SECTION_LINES = {
    'SD1': 'Supplementary data 3. Steady-state epiblast ATAC-seq meta-analysis tables, including aggregate profiles, per-sample values and statistical tests (Data for Fig. 3A and Fig. S3A).',
    'SD2': 'Supplementary data 4. PCA coordinates for steady-state WT ATAC-seq samples (Data for Fig. S3A).',
    'SD3': 'Supplementary data 5. Source tables for the selected C3-linked loci highlighted in browser views, including locus definitions, directionality summaries and browser-panel manifests (Data for Fig. 3B, Fig. S3B and Fig. S3C).',
    'SD4': 'Supplementary data 6. PRJNA926890 mutant accessibility statistics, including aggregate peak-set comparisons and locus-level and all-peak effects in both log-transformed and linear space (Data for Fig. 3C and Fig. S4A).',
    'SD5': 'Supplementary data 7. Matched cardiomyocyte and hematoendothelial differentiation source data, including sample annotation, stage alignment and replicate-level scores for global and subset C3 accessibility (Data for Fig. 3D and Fig. S4C).',
    'SD6': 'Supplementary data 8. Exact EC-related and mesoderm-related C3 peak sets and selected peak-level matched trajectory values (Data for Fig. 3D, Fig. S4B, Fig. S4C, Fig. S4D and Fig. S4E).',
    'SD7': 'Supplementary data 9. EpiSC-to-presomitic mesoderm progression source data, including sample annotation and global and subgroup C3 accessibility scores (Data for Fig. S4B and Fig. S4C).',
    'SD8': 'Supplementary data 10. Source data for BRM/BMP4 cardiac progenitor and cytokine-treated endothelial progenitor analyses, including sample annotation, replicate-level scores and stage-wise statistics (Data for Fig. S4D and Fig. S4E).',
}

PREFIX_LINES = [
    'Supplementary files: Video 1. 4D tracking behavioural analysis. Example of cluster 05 cell behavior. Mesodermal, endothelial progenitor cell. Video 2. 4D tracking behavioural analysis. Example of cluster 04 cell behavior. Mesodermal, non-endothelial progenitor cell. Supplementary data 1. snATACseq differentially accessible peaks for the epiblast clusters with closest genes and genes sharing the same regulatory region. (Data for Fig. 1E). Supplementary data 2. snATACseq predicted transcription factor motif activity enriched in different epiblast clusters (Data for Fig. 2B).'
]

SECTION_INTRO = 'Supplementary data files for the section "Analysis of the signals that regulate epigenetic priming in the pre-gastrulation epiblast". Each Excel workbook contains one tab per source table and each tab is linked below to the figure panel it supports. Numbering starts at Supplementary data 3 because Supplementary data 1-2 are already used in earlier sections.'


def excel_col_name(n: int) -> str:
    out = ''
    while n > 0:
        n, rem = divmod(n - 1, 26)
        out = chr(65 + rem) + out
    return out


def infer_numeric(value: str):
    if value is None:
        return None
    v = value.strip()
    if v == '':
        return ''
    lower = v.lower()
    if lower in {'na', 'nan', 'none'}:
        return v
    try:
        if any(ch in v for ch in ['.', 'e', 'E']):
            x = float(v)
            if math.isfinite(x):
                return x
        else:
            return int(v)
    except Exception:
        return v


def sheet_xml(rows):
    lines = ['<?xml version="1.0" encoding="UTF-8" standalone="yes"?>', '<worksheet xmlns="http://schemas.openxmlformats.org/spreadsheetml/2006/main">']
    if rows:
        max_col = excel_col_name(max(len(r) for r in rows))
        lines.append(f'<dimension ref="A1:{max_col}{len(rows)}"/>')
    lines.append('<sheetViews><sheetView workbookViewId="0"/></sheetViews>')
    lines.append('<sheetFormatPr defaultRowHeight="15"/>')
    lines.append('<sheetData>')
    for r_idx, row in enumerate(rows, start=1):
        lines.append(f'<row r="{r_idx}">')
        for c_idx, value in enumerate(row, start=1):
            cell_ref = f'{excel_col_name(c_idx)}{r_idx}'
            if isinstance(value, (int, float)) and not isinstance(value, bool):
                lines.append(f'<c r="{cell_ref}"><v>{value}</v></c>')
            else:
                text = '' if value is None else str(value)
                lines.append(f'<c r="{cell_ref}" t="inlineStr"><is><t>{escape(text)}</t></is></c>')
        lines.append('</row>')
    lines.append('</sheetData>')
    lines.append('</worksheet>')
    return '\n'.join(lines)


def workbook_xml(sheet_names):
    sheets = '\n'.join(f'<sheet name="{escape(name)}" sheetId="{i}" r:id="rId{i}"/>' for i, name in enumerate(sheet_names, start=1))
    return '<?xml version="1.0" encoding="UTF-8" standalone="yes"?>\n<workbook xmlns="http://schemas.openxmlformats.org/spreadsheetml/2006/main" xmlns:r="http://schemas.openxmlformats.org/officeDocument/2006/relationships">\n<sheets>\n' + sheets + '\n</sheets>\n</workbook>'


def workbook_rels_xml(n_sheets):
    rels = '\n'.join(
        f'<Relationship Id="rId{i}" Type="http://schemas.openxmlformats.org/officeDocument/2006/relationships/worksheet" Target="worksheets/sheet{i}.xml"/>'
        for i in range(1, n_sheets + 1)
    )
    return '<?xml version="1.0" encoding="UTF-8" standalone="yes"?>\n<Relationships xmlns="http://schemas.openxmlformats.org/package/2006/relationships">\n' + rels + '\n</Relationships>'


def root_rels_xml():
    return '<?xml version="1.0" encoding="UTF-8" standalone="yes"?>\n<Relationships xmlns="http://schemas.openxmlformats.org/package/2006/relationships">\n<Relationship Id="rId1" Type="http://schemas.openxmlformats.org/officeDocument/2006/relationships/officeDocument" Target="xl/workbook.xml"/>\n</Relationships>'


def content_types_xml(n_sheets):
    overrides = ['<Override PartName="/xl/workbook.xml" ContentType="application/vnd.openxmlformats-officedocument.spreadsheetml.sheet.main+xml"/>']
    overrides.extend(
        f'<Override PartName="/xl/worksheets/sheet{i}.xml" ContentType="application/vnd.openxmlformats-officedocument.spreadsheetml.worksheet+xml"/>'
        for i in range(1, n_sheets + 1)
    )
    return '<?xml version="1.0" encoding="UTF-8" standalone="yes"?>\n<Types xmlns="http://schemas.openxmlformats.org/package/2006/content-types">\n<Default Extension="rels" ContentType="application/vnd.openxmlformats-package.relationships+xml"/>\n<Default Extension="xml" ContentType="application/xml"/>\n' + '\n'.join(overrides) + '\n</Types>'


def sanitize_sheet_name(name: str, used: set[str]) -> str:
    invalid = set('[]:*?/\\')
    clean = ''.join('_' if ch in invalid else ch for ch in name)
    clean = clean[:31] or 'Sheet'
    base = clean
    i = 2
    while clean in used:
        suffix = f'_{i}'
        clean = base[:31-len(suffix)] + suffix
        i += 1
    used.add(clean)
    return clean


def dedupe_preserve(seq):
    seen = set()
    out = []
    for x in seq:
        if x not in seen:
            seen.add(x)
            out.append(x)
    return out


def sup_number(package_id: str) -> int:
    return int(package_id.replace('SD', '')) + OFFSET


def load_manifest():
    with MANIFEST.open(newline='') as fh:
        return list(csv.DictReader(fh))


def load_csv_rows(path: Path):
    with path.open(newline='') as fh:
        return [[infer_numeric(v) for v in row] for row in csv.reader(fh)]


def write_xlsx(rows_for_sheets, outpath: Path):
    used = set()
    sheet_names = [sanitize_sheet_name(name, used) for name, _ in rows_for_sheets]
    with zipfile.ZipFile(outpath, 'w', compression=zipfile.ZIP_DEFLATED) as zf:
        zf.writestr('[Content_Types].xml', content_types_xml(len(rows_for_sheets)))
        zf.writestr('_rels/.rels', root_rels_xml())
        zf.writestr('xl/workbook.xml', workbook_xml(sheet_names))
        zf.writestr('xl/_rels/workbook.xml.rels', workbook_rels_xml(len(rows_for_sheets)))
        for idx, (_, rows) in enumerate(rows_for_sheets, start=1):
            zf.writestr(f'xl/worksheets/sheet{idx}.xml', sheet_xml(rows))


def build_workbooks(entries):
    grouped = defaultdict(list)
    for row in entries:
        grouped[row['proposed_supplementary_data_id']].append(row)
    workbook_index = []
    for package_id in sorted(grouped, key=lambda x: int(x.replace('SD', ''))):
        rows = grouped[package_id]
        rows_for_sheets = []
        for row in rows:
            path = ROOT / row['file_path']
            rows_for_sheets.append((TAB_NAMES.get(path.name, path.stem[:31]), load_csv_rows(path)))
        outpath = OUTDIR / f'Supplementary_Data_{sup_number(package_id)}.xlsx'
        write_xlsx(rows_for_sheets, outpath)
        workbook_index.append((package_id, outpath.name, rows))
    return workbook_index


def write_section_files(workbook_index):
    section = PREFIX_LINES[:] + ['']
    for package_id, _, _ in workbook_index:
        section.append(SECTION_LINES[package_id])
    section_text = '\n'.join(section) + '\n'
    (OUTDIR / 'supplementary_data_section_fig3_S3_S4.txt').write_text(section_text)
    (OUTDIR / 'supplementary_data_section_fig3_S3_S4.md').write_text(section_text)

    readme = [SECTION_INTRO, '']
    for package_id, xlsx_name, rows in workbook_index:
        fig_support = ', '.join(dedupe_preserve(token.strip() for r in rows for token in r['figure_support'].split(';') if token.strip()))
        readme.append(f'Supplementary data {sup_number(package_id)}: {PACKAGE_DESCRIPTIONS[package_id]}')
        readme.append(f'Workbook: {xlsx_name}')
        readme.append(f'Figure panels: {fig_support}')
        readme.append('Tabs:')
        for r in rows:
            src = Path(r['file_path'])
            tab_name = TAB_NAMES.get(src.name, src.stem[:31])
            readme.append(f'- `{tab_name}` ({r["figure_support"]}): {r["description"]}. Source file: `{r["file_path"]}`.')
        readme.append('')
    text = '\n'.join(readme) + '\n'
    (OUTDIR / 'README_supplementary_data_fig3_S3_S4.md').write_text(text)
    (OUTDIR / 'README_supplementary_data_fig3_S3_S4.txt').write_text(text)


def write_folder_manifest(workbook_index):
    with (OUTDIR / 'supplementary_data_file_index.csv').open('w', newline='') as fh:
        w = csv.writer(fh)
        w.writerow(['supplementary_data_id', 'supplementary_data_number', 'workbook', 'tab_name', 'figure_support', 'source_csv', 'description'])
        for package_id, xlsx_name, rows in workbook_index:
            for r in rows:
                src = Path(r['file_path'])
                w.writerow([package_id, sup_number(package_id), xlsx_name, TAB_NAMES.get(src.name, src.stem[:31]), r['figure_support'], r['file_path'], r['description']])


def zip_output():
    if ZIPPATH.exists():
        ZIPPATH.unlink()
    with zipfile.ZipFile(ZIPPATH, 'w', compression=zipfile.ZIP_DEFLATED) as zf:
        for path in sorted(OUTDIR.rglob('*')):
            if path.is_file():
                zf.write(path, path.relative_to(ROOT))


def main():
    if OUTDIR.exists():
        shutil.rmtree(OUTDIR)
    OUTDIR.mkdir(parents=True, exist_ok=True)
    entries = load_manifest()
    workbook_index = build_workbooks(entries)
    write_section_files(workbook_index)
    write_folder_manifest(workbook_index)
    zip_output()
    print(f'Wrote {len(workbook_index)} workbooks to {OUTDIR}')

if __name__ == '__main__':
    main()
