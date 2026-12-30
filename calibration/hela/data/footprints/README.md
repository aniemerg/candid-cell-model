# HeLa footprint observation model

## Sources and units

[Arango et al. 2018](https://doi.org/10.1016/j.cell.2018.10.030), GSE102113,
provides two WT HeLa CDS footprint FPM values per transcript. The original
extraction and units are described in [the mRNA source notes](../mrna/README.md).
FPM is library-normalized count, without a length division.

[Park et al. 2016](https://doi.org/10.1016/j.molcel.2016.04.007), GSE79664,
provides raw asynchronous HeLa footprint counts and RNA counts in two
replicates. [The allocation source notes](../allocation/README.md) describe
extraction and mapping. Each replicate is normalized on the matched support
before averaging. The synchronized conditions are excluded.

[Guo et al. 2010](https://doi.org/10.1038/nature09267), GSE21992,
provides mock-transfected HeLa at 32 h. The footprint
[GSM546920](https://ftp.ncbi.nlm.nih.gov/geo/samples/GSM546nnn/GSM546920/suppl/GSM546920_fp_mock_32hr_quantification.txt.gz)
combines runs 1–2 and the paired RNA
[GSM546921](https://ftp.ncbi.nlm.nih.gov/geo/samples/GSM546nnn/GSM546921/suppl/GSM546921_mrna_mock_32hr_quantification.txt.gz)
combines runs 1–3. These are pooled runs, with no independent biological
replicate variance available here. The paper used coding-exon footprint
reads and ORF feature lengths. The two supplied files have identical
feature lengths and accessions. Their reported RPKM values equal
(10^9 C/(N L_{nt})), where C is the reported count, N is the reported
library size and L is the feature length. The sum of extracted counts can
be smaller than N. The library size is not the number of reads in our
matched gene subset. The precise historical transcript annotations and RNA
counting conventions can differ from the modern stocks.

The Guo extraction retains source accession, symbol, feature length,
counts, RPKM and library sizes. HGNC approved symbols or unique historical
aliases resolve names. A symbol mapping alone does not prove isoform
identity. The release requires a unique resolved gene and ORF length within
5% of the canonical protein length. Unmatched, ambiguous, mismatched and
zero-count rows remain visible in coverage. Zeros are nondetections.

## Observation model

For protein synthesis flux J in chains/hour and sequence length L in amino
acids, the fixed-flux reference occupancy is J L/(3600 × 6). The relative
footprint predictor has weights proportional to

    reference × exp(beta × [ln(M/J) − center] + gamma × ln(L/300) + gene_effect)

M is the modeled transcript stock. Reference uses zero coefficients.
RNA-only weights are M L, assuming equal density per template. Blend fits
beta alone. Length fits beta and gamma. Gene adds bounded, partially pooled
gene residuals from the two development studies. All weights are normalized
on the supplied support. The original protein owner retains J and its ATP
cost. These are predicted assay shares, with unknown assay scale.

The model was frozen before opening Guo quantification. Arango and Park
were already examined and are exploratory development data. Huber loss
weights studies equally, with separate intercepts and ridge penalty.
Family folds keep HGNC named-family components together across studies.
Study-transfer fits parameters using only one study. The pooled gene
correction uses robust cross-study variance estimates and clips raw log
residuals to ±ln(4). For a one-study fit the shrinkage weight is 0.5.
The default is the length proxy, selected before Guo release. Gene effects
perform better on Guo but can include persistent gene-specific mapping or
recovery bias as well as biological differences.

The Guo RNA conditional baseline uses measured Guo RNA counts and is not a
forecast. The positive common support excludes undetected genes. The
all-mapped count deviance also includes zero footprint counts. It is a
descriptive multinomial score, not a significance test. RPKM divides
predicted and observed counts by the same feature length. The RPF/RNA
proxy has additional RNA denominators. Their centered log errors are
algebraically related to count errors, while ranks can differ.

RPFs reflect ribosome residence and recovery, including pausing, sequence
and nuclease biases, monosome selection, missing disomes, isoform mapping
and library preparation. RNA-seq is sensitive to RNA capture and effective
length. Neither relative count shares nor RPKM give absolute occupancy,
elongation speed or completed protein flux. The assumed 3–12 aa/s range,
10-aa spacing and 25–100% active-template scenarios are conditional physical
checks. Equating all assay shares to physical occupancies gives an empty
global feasible interval on this support. This is evidence against that
identification under these assumptions. The model does not rescale
synthesis to make the shares feasible.

## Reproduction

Download the two Guo files above and the [HGNC complete set](https://storage.googleapis.com/public-download-files/hgnc/tsv/tsv/hgnc_complete_set.txt).
The extraction script checks the pinned SHA-256 values. From this directory
run `python extract_guo.py fp.txt.gz mrna.txt.gz hgnc_complete_set.txt`.
The HGNC snapshot changes over time, so the pinned version is needed.

From the worktree run
`PYTHONPATH=src:. python -B -m calibration.hela.footprints freeze` to
create or verify the forecast, and `PYTHONPATH=src:. python -B -m
calibration.hela.footprints release` to score Guo after release.
The frozen settings and forecast hashes identify the pre-release
snapshot. Development inputs are the frozen allocation forecasts and Park
transfer table. Runtime functions in `runs.hela.footprints` expose
relative shares, expected counts for a specified assigned library depth,
and physical occupancy bounds conditional on explicit assumptions.
