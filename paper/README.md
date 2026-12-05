# Nucleic acid contamination in public proteomics data — analysis code

Analysis code and input tables for the article *"Nucleic acid contamination in public proteomics data: prevalence, association with peptide identification, and the nucleoqc quality-control tool"*. The quality-control tool is the `nucleoqc` package in the parent folder (install it first: `pip install ..`).

All data are public in PRIDE. Scripts read PRIDE files by HTTPS range requests (three 4 MB chunks per file). Peptide searches use Sage 0.14.7 and Comet 2026.03.0 (paths passed on the command line); rescoring uses mokapot 0.10. Python 3.12 with numpy, scipy, statsmodels, pandas, matplotlib, openpyxl and mokapot.

## Pipeline and the manuscript results each step supports

| Step | Script(s) | Main outputs | Manuscript |
|---|---|---|---|
| Random PRIDE atlas | `atlas.py`, `atlas_retry.py`, `atlas_analysis.py` | `atlas.tsv`, `atlas_figure.png` | Prevalence; Fig. S1; Table S1 |
| Protocol annotation (manual review) | `protocol_annotation.py` (+ `annotation_manual.json`) | `protocol_annotation_results.txt` | Protocol features; Fig. 2; Table S2 |
| Protocol model, Firth sensitivity analysis | `firth_sensitivity.py` | `firth_sensitivity_results.txt` | Protocol features; Supplementary Note S3 |
| Threshold sensitivity | `sensitivity.py` | `sensitivity_results.txt` | Robustness |
| Partial vs whole-file reading | `chunks_vs_whole.py` | `chunks_vs_whole.tsv`, `chunks_vs_whole_results.txt` | Methods / Results (partial reading) |
| Representativeness (raw-only projects) | `representativeness.py` | `representativeness.tsv`, `representativeness_results.txt` | Prevalence; Table S9 |
| Spectra without identification | `impact.py`, `impact_analysis.py` | `impact_spectra.npz`, `impact_figure.png` | Spectra section; Fig. S2 |
| Peptide identification (Sage) | `identifications.py --one-step`, `identifications_analysis.py _1p` | `identifications_1p.tsv`, `ids_spectra_1p.tsv` | Identification; Fig. 4; Table S3 |
| Example spectra of one phosphopeptide with and without nucleobase | `spectra_figure.py` | `spectra_figure.pdf`, `spectra_figure_results.txt` | Spectra section; Fig. 3 |
| Matching on charge, RT, intensity | `matching.py`, `matching_loss.py` | `matching_intensity.npz`, `matching_results.txt` | Robustness; Fig. 5; Fig. S6 |
| Second engine (Comet) | `comet_search.py` | `comet_ids.tsv`, `comet_results.txt` | Robustness; Fig. 5; Table S4 |
| Quantification (TMT) | `quantification.py` | `quantification_results.txt` | Identification section |
| Nuclease natural experiment | `nuclease_search.py`, `nuclease_measure.py`, `nuclease_analysis.py` | `nuclease_candidates.json`, `nuclease_experiment.tsv` | Nuclease section; Table 1; Fig. S4; Table S5 |
| Nuclease cross-section | `nuclease_cross_section.py` | `nuclease_cross_section.tsv`, `nuclease_cross_section_results.txt` | Nuclease section; Table S6 |
| Software rescue | `rescue.py`, `rescue_analysis.py` | `rescue.tsv`, `rescue_figure.png` | Rescue section; Fig. S5; Table S7 |
| Adducts (open search) | `mechanism_open_search.py` | `mechanism_open_search_results.txt` | Rescue / mechanism |
| Isolation purity | `mechanism_isolation_purity.py` | `mechanism_isolation_purity_results*.txt` | Rescue / mechanism |
| Extended ion panel, RNA vs DNA | `base_panel.py`, `table_s10.py` | `base_panel_results.txt`, `table_s10.tsv` | Methods / Results; Table S10 |
| nucleoqc independent validation | `validation_independent.py`, `validation_extended.py`, `nucleoqc_calibration.py` | `validation_*.tsv`, `calibration_data.tsv`, `nucleoqc_calibration_results.txt` | nucleoqc section; Fig. 6; Table S8 |
| Bland–Altman agreement of the loss estimate | `bland_altman.py` | `bland_altman_figure.png`, `bland_altman_results.txt` | nucleoqc section; Fig. S8 |
| MS3 check (SPS-MS3 scans read as MS2 before nucleoqc 0.2.1) | `ms3_impact.py` | `ms3_impact.tsv`, `ms3_impact_results.txt` | Methods (contamination metric) |
| RNA/DNA call in projects of known composition | `type_validation.py search / plan / measure / analyse` | `type_validation.tsv`, `table_s11.tsv` | nucleoqc section; Table S11 |
| Excess at 0.1–2 % nucleobase (spectrum intensity) | `low_band.py`, `low_band_analysis.py` | `low_band_spectra.tsv` | Dose–response; Fig. 4 legend; Robustness (d) |
| Absolute vs relative nucleobase intensity | `absolute_intensity.py` | (printed) | Dose–response; Discussion (mechanism) |
| Rescoring (mokapot) and distinct peptides | `rescoring_search.py`, `rescoring_analysis.py`, `identifications_analysis.py _hs / _mk / _mk2` (+ `pride_ftp_locations.py` when the PRIDE API is down) | `rescoring_psms.tsv.gz`, `identifications_{hs,mk,mk2}.tsv`, `rescoring_peptides.tsv`, `table_s12.tsv` | Rescue section; nucleoqc loss range; Table S12 |
| Controlled protocol comparison (Potel et al. 2018, PXD008289) | `potel_measure.py` (+ `remote_zip.py`), `potel_analysis.py` | `potel_runs.tsv`, `potel_spectra.tsv.gz`, `table_s13.tsv` | Nuclease section; Table S13 |
| nucleoqc in data-independent acquisition (DIA/SWATH) | `dia_survey.py`, `dia_followup.py` | `dia_candidates.json.gz`, `dia_survey.tsv`, `dia_followup.tsv` | nucleoqc section; Limitations; Supplementary Note S4; Table S14 |
| Supplementary workbook | `supplementary_tables.py` | `Supplementary_Tables.xlsx` | Tables S1–S14 |
| Table-of-contents graphic | `toc_graphic.py` | `toc_graphic.pdf`, `.png`, `.tif` | Graphical abstract (same spectra as Fig. 3) |
| Main figures (vector) | `figures.py` | `figures/fig2–5.pdf` | Figs. 2, 4, 5 and 6 (`fig3–5.pdf` in that order; Fig. 1 is a schematic overview, not generated by code; Fig. 3 comes from `spectra_figure.py`) |

`nucleic_census.py` holds the helpers shared by the other scripts (PRIDE API, range reads, MGF parsing, recalibration); its own census was an early exploratory step superseded by the atlas.

## Running the scripts

Run the scripts from this folder. Steps that only read the included tables run offline: `atlas_analysis.py`, `protocol_annotation.py analyse`, `sensitivity.py`, `identifications_analysis.py _1p`, `impact_analysis.py`, `nuclease_analysis.py`, `nuclease_cross_section.py analyse`, `firth_sensitivity.py`, `nucleoqc_calibration.py`, `bland_altman.py`, `type_validation.py analyse`, `low_band_analysis.py`, `absolute_intensity.py`, `rescoring_analysis.py`, `potel_analysis.py`, `supplementary_tables.py` and `figures.py`. mokapot's training is not exactly reproducible between runs: repeated runs of `rescoring_analysis.py` change per-file rates by less than 0.5 percentage points.

Steps that search or re-read spectra need network access to PRIDE, and Sage 0.14.7 or Comet 2026.03.0 where stated. They keep the spectra read from PRIDE (`.pkl`), the mzML files written for Sage and the Sage results in a work folder: `search_work/` in this folder, or the folder given by the `NUCLEOQC_SEARCH_WORK` environment variable. `spectra_figure.py` re-reads two files of PXD023674 (about 24 MB) with the same chunks as `rescoring_search.py` and checks each spectrum against `rescoring_psms.tsv.gz`; it needs network access but not Sage. Later steps (`matching.py`, `quantification.py`, `base_panel.py`, `table_s10.py`, `rescue_analysis.py`, `comet_search.py`) read that folder, so run `identifications.py` first. `toc_graphic.py` re-reads the same chunks as `spectra_figure.py`. `dia_survey.py` takes its candidate projects from `dia_candidates.json.gz`, the PRIDE keyword searches used in the article (PRIDE search results change over time; delete the file to search again), and resumes from `dia_survey.tsv`; `dia_followup.py` reads `dia_survey.tsv`.

## Data files

Tables are tab-separated with English column names; they are the same tables, with the same column names, as the sheets of `Supplementary_Tables.xlsx` (Table S14 joins `dia_survey.tsv` and `dia_followup.tsv`, with a `source` column). `nb10` / `nb2` = fraction of MS2 spectra with adenine or guanine ≥10 % / ≥2 % of the base peak; `nb` in `ids_spectra_1p.tsv` = nucleobase intensity relative to the base peak for each spectrum. The two largest per-spectrum tables (`rescoring_psms.tsv.gz`, `potel_spectra.tsv.gz`) are gzip-compressed and are read as they are.

## Licence

MIT (code). PRIDE data remain under their original licences.
