# SPOT protein turnover transfer

[Zecha et al. 2022](https://doi.org/10.1038/s41467-021-27639-0) measured HeLa protein labeling using dSILAC and dSILAC–TMT. [Supplementary Data 1](https://pmc-oa-opendata.s3.amazonaws.com/PMC8748498.1/41467_2021_27639_MOESM4_ESM.xlsx) provides processed protein-group and peptidoform results. The [frozen comparison](../frozen/whole-chain.md) uses the predictions in [protein.csv](../frozen/protein.csv). The training input derives from [Zecha et al. 2018](https://doi.org/10.1074/mcp.RA118.000583). The studies share authors and related methods, which limits independence.

## Interpretation

The extraction uses only the protein columns. In the Explanation sheet, `comb.K` denotes the combined turnover fit for the peptidoform or protein according to its column group. In pSILAC-TMT, column 33 is the protein K in h⁻¹. Its value repeats across peptidoform rows. The same protein may have different fits for each culture and label-loss or incorporation type. The rule for combining these was clarified after the schema and first target rows were visible. Each distinct group, culture and type fit is counted once. Conflicting fits are excluded. Each culture contributes the median of its available types, then the protein estimate is the median of at least two cultures.

Require a single protein group ID and a unique base accession, with consistent gene names across the group. Isoforms of the same accession are allowed. The QTRT2 rows with IDs 8774;8773 remain in the extracted fits as descriptive records and are excluded from scores. The paper applies KRAB filtering to evidence entries before combined fitting. The aggregate KRAB flag is descriptive and adds no exclusion to the main comparison. The fit must have a positive finite K. The [fit records](release/fits.csv) retain A, B, K, R², label state, type and mapping flags. No peptide sequences are retained.

In pSILAC the protein columns contain new/pre-existing ratios. The methods describe log transformation for median aggregation and reversal of heavy/light for heavy-start cultures. The reported N/P values already have the new/pre-existing orientation. Convert each ratio R to R/(1+R), then average the fractions across at least two cultures at each time. The [ratio records](release/ratios.csv) retain missing values. This readout is separate from the fitted K comparison.

## Results

[Coverage](release/coverage.csv) includes both proteins for K, with four cultures for QTRT1 and two for QTRT2. The respective K values are 0.0357093 and 0.0427525 h⁻¹. The forecast adds ln(2)/24.67 h to intrinsic loss. At this growth assumption the mean absolute log₂ errors are 0.04658 for the cell, 0.13010 for raw and 0.24236 for typical. The [summary](release/summary.csv) also shows 20 h and 30 h doubling assumptions. These are illustrative sensitivities.

Both proteins have sufficient ratio cultures only at 24 h. Their observed mean new fractions are 0.52182 and 0.47255. The [fraction scores](release/fraction_scores.csv) show the individual discrepancies. The frozen rule requires two covered times for a summary score, so neither protein contributes to that summary. No labeling offset is fitted.

## Reproduce

From the worktree root, with openpyxl installed, supply the local workbook and a new output directory.

```sh
python3 -B calibration/hela/qtrt_integration/spot/extract.py /path/to/spot.xlsx /path/to/new-output
```

The command streams the two sheets and saves compact numeric records, culture and time aggregates, scores and source provenance. [Source metadata](release/source.json) records the workbook checksum.
