# Cyber Seeding maize case study reproducibility files

This archive accompanies the Cyber Seeding maize case study. Figure S5 compares field observations for the two tails at all six selection fractions in Figure 5C.

## Run the analyses

Use Python 3.12. The package specifies Python 3.12.16 and the versions in `requirements.txt`. This revision re-ran the analyses; the actual environment is recorded in `results/python_environment.txt`. From the extracted archive directory, run:

```bash
python -m pip install -r requirements.txt
python run_analysis.py --output reproduced
```

The `results/` directory contains the delivered run. The command writes new results to `reproduced/` and requires no access to the Cyber Seeding backend. Numeric TSV contents can be reproduced with the pinned environment. PDF metadata and gzip headers may vary between runs. `SHA256SUMS.txt` records the checksums of the delivered files.

| Analysis | Input | Script | Results |
|---|---|---|---|
| Six-participant timing | `data/timing/Operation_Time_Converted_Seconds.csv` | `scripts/analyze_operation_time.py` | `results/timing/` contains per-task statistics, participant totals, cumulative statistics, and Figure 3 in PDF and 600 dpi PNG |
| Parental cross-validation | `data/parental/DeepGxE_fold_metrics.csv` and `data/parental/parental_cv_performance_archived.tsv` | `scripts/aggregate_parental_cv.py` | `results/parental_cv/` contains the 45-row data for Supplemental Table S7, fold aggregation and source checks, model summaries, and the five-environment EW input to the hybrid comparison |
| Hybrid assessment and enrichment | `data/hybrid/summary_results-6210.txt`, web score references, and regenerated parental EW estimates | `scripts/run_maize_dtt_sensitivity.py` | `results/hybrid/` contains metrics, rankings, overlaps, complete test results, figures, and a JSON summary |
| Observed traits by W1 ranking group | `data/hybrid/summary_results-6210.txt` and the regenerated W1 ranks | `scripts/analyze_w1_observed_traits.py` | `results/w1_observed_traits/` contains Figure S5, plot data, sample counts and quartiles |

## Six-participant timing comparison

The CSV contains 12 participant–interface records covering four tasks and 48 elapsed times in seconds. Participant codes P1–P6 identify the paired records. Timing covers start of configuration through successful submission. Queueing and backend execution times are excluded.

The script aligns each participant's web and CLI records, checks each cumulative total against its four component times, and calculates cumulative means, sample standard deviations, paired time savings, and CLI-to-web ratios of means. The task-level analyses use the two-sided exact Wilcoxon signed-rank test and a single Holm correction family of four tests. Each task has an unadjusted P of 0.03125 and an adjusted P of 0.125. Figure 3 uses raw-time boxplot statistics on a logarithmic axis.

## Parental cross-validation and hybrid metrics

Parental phenotypes were measured in 2014, and hybrid trial phenotypes in 2015. JL denotes Changchun City, Jilin Province. The 75 DeepG×E fold records cover three traits and five environments. The fold identifiers ENV1–ENV5 correspond to BJ, HN, HeB, JL, and LN, respectively. The script verifies this mapping against the archived fold aggregates and calculates each revised RMSE as the arithmetic mean of the square roots of the five fold MSEs. The archived PCC columns and the GBLUP and random forest RMSE summaries are supplied in `data/parental/parental_cv_performance_archived.tsv`. The authors confirmed that all three models used five-fold cross-validation with seed 42, and that PCC and RMSE are arithmetic means of held-out-fold metrics. The GBLUP and random forest fold-level records are unavailable in this archive, so their reported means are retained from the exported summaries; only DeepG×E fold-level RMSE aggregation is independently recalculated. For DeepG×E, all environment records of a given parent belong to the same fold. A shared seed does not by itself prove identical fold assignment across implementations.

The combined hybrid table has 6,210 crosses in each of BJ, HeB, HN, JL, and LN. The public analysis input, `data/hybrid/summary_results-6210.txt`, retains only the two record types used for the reported hybrid analyses: field-observed phenotypes (`Observed`) and DeepG×E-predicted phenotypes (`DeepGxE`). The analysis panel comprises 62,100 records (31,050 per label, including records with missing observed trait values). Hybrid predictions from other models are excluded. This filtering applies only to the hybrid input; the parental cross-validation summaries still include GBLUP, random forest and DeepG×E. See [the hybrid data dictionary](data/hybrid/data_description.txt) for the file format, variable definitions, environment codes and missing-value handling. Hybrid PCC and RMSE use all available matched prediction–observation pairs within each trait–environment combination. The study traits are days to tasseling (DTT, days), plant height (PH, cm), and ear weight (EW, g). The descriptive EW comparison joins each environment's parental fold-mean RMSE with its retrospective hybrid RMSE and signed bias.

`data/parental/237_env_phenotype.tsv.gz` provides the parental phenotype export. `data/parental/Table_S6_model_configurations.tsv` documents the reported model configurations. Project operation records and unrelated interface screenshots are excluded from this public analysis archive. The supplied data reproduce the analyses starting from the recorded timing, fold summaries, and processed predictions. Rebuilding the full model training and genotype inference would require the precise genotype inputs, full split assignments, checkpoints, and backend code versions.

## Ranking, enrichment and sensitivity

The script averages each cross's predicted traits equally across five environments and applies traitwise increasing min–max normalization. W1 uses relative weights (0.3, 0.2, 0.5), W2 uses (0, 0.2, 0.5), and W3 uses (−0.3, 0.2, 0.5) for DTT, PH, and EW. The weights are divided by their absolute sum. Rankings are sorted by score in descending order and hybrid identifier in ascending order.

Each environment's observed ranking uses the complete three-trait cases and the corresponding weight vector. The predicted set size k is based on the fixed universe of 6,210 crosses, and the observed target size m is based on the complete cases in that environment. Both sizes are rounded half up. The overlap h is the intersection within the same tail. The expected overlap under uniform selection is km/N, the enrichment is h/(km/N), and the one-sided exact hypergeometric P value is Pr(X ≥ h).

Benjamini–Hochberg adjustment uses two distinct families. The 60 W1 tests cover five environments, two tails, and six fractions from 10% to 20% in 2 percentage point increments. The 30 sensitivity tests cover three weight vectors, five environments, and two tails at 10%. Each predicted 10% tail contains 621 crosses. The archived negative-DTT input is used to check W3 provenance. The web score references independently check four displayed W1 scores and ranks.

## Field-observed trait distributions by W1 ranking group

Use the single W1 ranking for all five environments. For each fraction (10, 12, 14, 16, 18 and 20%), select the first and last k crosses, then match their measured records and retain three-trait complete cases within each environment. No missing cross is replaced. Fractions within a tail are nested. Boxes use linearly interpolated quartiles, median and 1.5-IQR whiskers with individual outliers.

Run only Figure S5 from the archive root:

```bash
python scripts/analyze_w1_observed_traits.py --input data/hybrid/summary_results-6210.txt --ranking-reference results/hybrid/tables/candidate_scores_ranks_and_groups.tsv --output reproduced/w1_observed_traits
```

- W1_observed_plot_data.tsv contains measured DTT (days), PH (cm), EW (g), hybrid, environment, W1 rank, tail, percent and nominal k. Do not pool repeated crosses across fractions.
- W1_observed_description.tsv reports assigned and complete counts and quartiles for each of 180 boxes.
- W1_observed_median_differences.tsv contains 90 descriptive differences (Top median minus Bottom median).
- Figure S5 is supplied as vector PDF and 600 dpi PNG.

## Manuscript figure and table mapping

| Manuscript component | File or directory |
|---|---|
| Figure 3 and Supplemental Table S5 | `results/timing/Figure3.pdf`, `Figure3.png`, and timing TSV files in the same directory |
| Supplemental Tables S6 and S7 | `data/parental/Table_S6_model_configurations.tsv` and `results/parental_cv/parental_cv_performance_full.tsv` |
| Figure 5B, Supplemental Figure S2, and Supplemental Table S8 | `results/hybrid/tables/hybrid_prediction_metrics_and_bias.tsv` and `EW_parental_cv_vs_hybrid_evaluation.tsv` in the same directory |
| Figure 5C, Supplemental Figure S3, and Supplemental Table S9 | `results/hybrid/tables/W1_enrichment_10to20pct_60tests.tsv` and the corresponding PDF and PNG files in `results/hybrid/figures/` |
| Supplemental Figure S4 and Supplemental Tables S10 and S11 | `results/hybrid/tables/pairwise_candidate_overlap_10pct.tsv`, `DTT_sensitivity_enrichment_10pct_30tests.tsv`, and the Figure S4 outputs |
| Supplemental Figure S5 | Numeric results and PDF/PNG outputs in `results/w1_observed_traits/` |

`figures_as_submitted/` contains the original layout or screenshot assets extracted from the submitted Word figures. It includes the assembled manuscript Figure 5. The executable Figure 5 redraw in `results/hybrid/figures/` uses the same website panel, hybrid PCC and enrichment values. The corresponding embedded analysis figures are the exact images in `figures_as_submitted/`. Executable Python and R redraws use identical statistical inputs but differ slightly in typography and layout from the embedded Figure 3 and Figure 5. Statistical results have been independently reproduced. The R output is the previously verified run; R was not installed in the current runtime.

## Primary data availability

The authors confirm that parental and hybrid genotype and phenotype source data are available in the [ZEAMAP CUBIC-related resource](https://ftp.cngb.org/pub/CNSA/data3/CNP0001565/zeamap/99_MaizegoResources/01_CUBIC_related/). The web platform is at https://db.genomics.cn/gs/login. The archive organizes the analysis-ready exports used in Figure 3, Figure 5 and the associated supplemental analyses; it does not redistribute full SNP matrices or rebuild the training backend. Reviewer credentials are not included.

## Maize resource references

- Liu et al. (2020). CUBIC: An atlas of genetic architecture promises directed maize improvement. *Genome Biology*, 21, 20. https://doi.org/10.1186/s13059-020-1930-x
- Xiao et al. (2021). The genetic mechanism of heterosis utilization in maize improvement. *Genome Biology*, 22, 148. https://doi.org/10.1186/s13059-021-02370-7

## Figure 3: standalone R code and output

From the archive root, with R >= 4.0:

```bash
Rscript scripts/plot_figure3.R data/timing/Figure3_Table_S5.tsv reproduced/figure3_R
```

The base-R script produces PDF, 600 dpi PNG, task statistics, cumulative statistics and boxplot statistics. The existing R-verified outputs and session info are retained under `results/timing/R_verified_previous/`. This revision independently verified the paired times and statistical results in Python; it did not execute R again. The signed-rank statistic convention differs (R uses positive rank sum 21; SciPy uses min of positive and negative sums 0); the exact two-sided P values coincide.

## Figure 5: standalone analysis and plotting

From the archive root, run the following (the parent-CV output is already provided):

```bash
python scripts/run_maize_dtt_sensitivity.py --input data/hybrid/summary_results-6210.txt --output reproduced/hybrid --parental-ew-cv results/parental_cv/parental_DeepGxE_cv_EW.tsv --archived-negative-reference data/hybrid/archived_negative_DTT_enrichment.tsv --web-panel data/hybrid/Figure5A_web_ranking.png --web-score-reference data/hybrid/web_display_reference.tsv
```

The output includes the PDF and PNG redraw of Figure 5 (panel A retains the web screenshot; panels B and C are generated from data), full prediction metrics, normalized weights, candidate rankings, intersection counts, enrichment ratios, exact hypergeometric probabilities and BH q values. Use the original embedded image if precise layout matching is required.

## Model configuration and source update

GBLUP and random forest were fitted separately by trait and environment without environmental covariates. The DeepG×E model family builds on the multimodal fusion framework described by Zou et al. (2025). DeepG×E_pro uses BiLSTM or Transformer encoders to represent continuous environmental time series and fuses the resulting environmental features with genotypic features. The simplified DeepG×E model used in this maize case study integrates CNN-derived genotypic features with learned embeddings of discrete environment identifiers supplied in the phenotype table. The archived hybrid predictions were generated using this simplified model, not DeepG×E_pro. The archive does not rebuild the training backend. `tables_as_submitted/` contains the native Word table contents exported as TSV files, including model configurations and reported analysis tables.

- Karikari et al. (2020), BMC Plant Biology, 20, 404. https://doi.org/10.1186/s12870-020-02604-z
- Yao et al. (2025), Molecular Plant, 18, 527–549. https://doi.org/10.1016/j.molp.2025.01.020
- Zou, Q., Tai, S., Yuan, Q., Nie, Y., Gou, H., Wang, L., Li, C., Jing, Y., Dong, F., Yue, Z., Rong, Y., Fang, X., & Xiong, S. (2025). Large-scale crop dataset and deep learning-based multi-modal fusion framework for more accurate G×E genomic prediction. *Computers and Electronics in Agriculture, 230*, 109833. https://doi.org/10.1016/j.compag.2024.109833
