# HeLa RNA stocks and an intervention transfer

The runtime message stock is the same reference stock used by the
translation cohorts. It does not add a second transcription or translation
process. See `runs/hela/messages.py` and `runs/hela/transcripts.py`.

## Source and measurement

[Arango et al.](https://doi.org/10.1016/j.cell.2018.10.030) WT BRIC-seq
provides the reference apparent loss rates. [Nagaraj et al.](https://doi.org/10.1038/msb.2011.81)
provides relative RNA stocks. The total of 580,000 mRNAs per cell is an
assumed scale. Unassigned translation cohorts partition the remaining stock
once. A transcript's conditional intrinsic loss is its apparent loss minus
the assumed source growth rate, floored at zero. The 24 h cap is a bound
used as a scenario value, and missing rates use the source median. These
are not observations of intrinsic loss. Reference transcription balances
intrinsic loss and model growth at the reference stock. Dilution is applied
once to the current stock. Changing growth does not reset transcription.

The independent time-course source is
[Wu et al., eLife 2019](https://doi.org/10.7554/eLife.45396),
[GEO GSE126520](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE126520),
with the [processed table](https://ftp.ncbi.nlm.nih.gov/geo/series/GSE126nnn/GSE126520/suppl/GSE126520_time_course_endogenous_genes.csv.gz).
Its SHA-256 is
`3c5cf7fb2711c488657fadda2fe0544ac17e04d8d27d22753e2d2d82ceccc223`.
GEO samples GSM3602948–GSM3602956 are HeLa WT, passages 8–12. The
baseline is untreated and later samples received 5 µg/mL actinomycin D.
The table contains Cufflinks FPKM from hg38 alignments. There are A/B
samples at 0 and 6 h and A only at 1–5 h. The labels alone do not establish
the independence of biological replicates. No external spike-in or absolute
per-cell calibration is established by this table.

The frozen forecast predates the numerical target release. The forecast
covers 10,921 unique uncapped positive source symbols with Nagaraj stocks.
The release links them to the target using the stocks' Ensembl gene IDs.
All 10,921 linked uniquely. There are 420 target-name disagreements,
which may include aliases and annotation differences. The IDs are the
linkage evidence, and these cases carry mapping uncertainty. The extracted
table retains the target name and original values including zeros and
missing values. No pseudocount is used.

## Scoring and limits

At each time, log2 fold change uses the mean log2 of the available
baseline replicates and the mean log2 of the designated endpoint
replicates. All designated values must be finite and positive. The primary
comparison is centered across the same matched genes at each time.
Centering removes a shared unknown scale, including a possible global
normalization shift. It cannot recover absolute RNA loss. No-growth
correction is identifiable from this relative comparison. The 6 h result
has 10,187 eligible genes and excludes 734 for missing or nonpositive
values. Per-sample coverage is in `outputs/messages/wu_coverage.csv`.

The locked gene-specific prediction has 6 h mean absolute error 0.521
log2 versus 0.491 for a median-rate baseline, with Spearman 0.531.
The raw gene forecast has directional information and excessive
variation for this assay. The fit to Hochstoeger WT from a different
label-chase study uses weight 0.86 on the log-rate contrast. Its 6 h
centered MAE here is 0.503. A post-release five-fold symbol-stem
cross-fit on Wu fits weights 0.25–0.27 and achieves 0.449 versus
0.491 for the baseline on the same held-out genes. Each fold fits the
6 h centered MAE on its training genes and uses training medians for
centering. Other times use the same fitted weight. This is an exploratory
within-intervention fit. Gene-family grouping cannot remove all pathway
or genomic dependence. A new study would be needed to establish transfer.

Uncentered FPKM ratios are also scored as a diagnostic. At 6 h the
no-change FPKM baseline has MAE 0.493 log2. The absolute-rate forecasts
cannot predict the unknown sample-wide FPKM scale. Actinomycin D can
alter degradation and growth, so the intervention-specific weight is
unsuitable as a direct estimate of balanced WT intrinsic decay. The
existing WT loss remains the model's reference scenario.

## Budget and reproduction

The reference budget in `outputs/messages/budget.csv` is in copies/cell/h.
At the reference growth, 124,193 transcripts/cell/h replace 107,896
intrinsically degraded and 16,296 growth-diluted copies. The generic
rate gives 124,727/cell/h at the same stock. Nucleotide costs use
assumed mean lengths of 1.5, 2 or 3 kb. At 2 kb the current scenario
requires about 248 million incorporated nucleotides/cell/h. Counting
NTP to NMP plus pyrophosphate hydrolysis as two high-energy phosphate
equivalents gives about 497 million equivalents/cell/h, before RNA
processing and other costs. This is a scenario, and should not be added
to an existing aggregate RNA budget without checking ownership.

`cohort_steps.csv` gives 6 and 24 h responses to transcription shutdown
and a half-transcription shift at constant reference growth. These are
analytic RNA responses, not protein synthesis rates. `source_growth_sensitivity.csv`
varies the borrowed source growth and model growth separately. A
changed model growth affects current dilution and does not change the
basal transcription calibration. `explicit_cohorts.csv` includes source
status and held-out 6 h coverage for each explicit protein gene.

From the checkout, with the sc03 environment available, run

```sh
PYTHONPATH=src:. ../sc03/.venv/bin/python -B -m calibration.hela.messages freeze
PYTHONPATH=src:. ../sc03/.venv/bin/python -B -m calibration.hela.messages release /path/to/GSE126520_time_course_endogenous_genes.csv.gz
PYTHONPATH=src:. ../sc03/.venv/bin/python -B -m calibration.hela.messages diagnostics
PYTHONPATH=src:. ../sc03/.venv/bin/python -B -m calibration.hela.messages crossfit
```

The first command uses only development inputs. The release command
extracts the designated HeLa columns and scores the frozen forecast.
The cross-fit is a separate exploratory analysis. The original forecast
and baseline remain unchanged.
