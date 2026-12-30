# HeLa compartment comparisons

The [frozen rules](../frozen/compartments.md) select exact QTRT1, QTRT2 and QTRTD1 symbols. Both studies and their table headers were known before the target lookup. The [source metadata](release/sources.json) records the input and forecast hashes.

## Fractionation

[Müller et al.](https://doi.org/10.1093/nargab/lqaf006) used 4sU labeling and nuclear/cytosolic fractionation in synchronized HeLa-S3 cells. The supplementary workbook also reanalyzes unsynchronized data. [Rows](release/halfpipe_rows.csv) retain the reported half-lives in minutes, UTR IDs and reliability flags. A unique UTR ID within each phase and the corresponding reliability flag are required, together with a positive finite half-life. Nuclear removal includes export and nuclear degradation.

[Coverage](release/halfpipe_coverage.csv) shows one QTRT1 and two QTRT2 rows in G1, one and three in mitosis, and one each in the unsynchronized reanalysis. Every target nuclear and joint reliability flag is zero. No estimate qualifies for scoring. G1 is the closest comparison, mitosis is descriptive, and the unsynchronized reanalysis carries no additional weight.

## Spatial readout

[Ren et al.](https://doi.org/10.1038/s41592-023-01829-8) used a 1 h EU pulse and chase with in situ measurements of labeled RNA location. The reported export parameter is the negative slope of nuclear labeled fraction over time, in fraction per hour. It is distinct from a first-order removal hazard.

Neither target appears in the 998-row panel or the 800-row kinetic table. [Spatial coverage](release/spatial_coverage.csv) preserves the denominators. [Spatial rows](release/spatial_rows.csv) has no target records.

## Scores and reproduction

[Scores](release/scores.csv) and [summaries](release/summary.csv) retain each phase, boundary and compartment. Both studies have zero covered genes for every comparison. Observations and errors remain blank. No parameters were fitted.

From the worktree root, provide the two local source files and a new output directory.

```sh
python3 -B calibration/hela/qtrt_integration/compartments/extract.py /path/to/halfpipe.zip /path/to/tempomap.xlsx /path/to/new-output
```

The script requires openpyxl and reads only the specified data sheets. Source SHA-256 values are `eb90317e192a5ac97f8a4d1ef35ec41e42ca65fdc4366320a2c0aec59208e936` for the Halfpipe archive and `4a0f2bfdcfed2c32049bf437aa33ab08b10c92597fba34177be5b8e2407048bf` for TEMPOmap.
