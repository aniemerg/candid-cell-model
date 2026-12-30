# Timing release extraction

The [frozen design](../frozen/design.md) specifies the comparison before the gene-level estimates were opened. The [release](release/) preserves the selected source rows and coverage. Both genes remain unscored.

## Reproduce

From the worktree root, run the following with Python 3 and openpyxl installed. The output directory must be new.

```sh
python3 -B calibration/hela/qtrt_integration/transfer/extract.py /path/to/sources /path/to/new-output
```

Supply `kinetics.csv`, `annotation.csv` and `fuchs.xlsx` from the links below. The command uses local files only. [Source metadata](release/sources.json) records SHA-256 checksums and original column names.

## Müller nuclear and cytosolic timing

[Müller et al.](https://doi.org/10.1371/journal.pcbi.1012059) measured polyadenylated RNA in HeLa-S3 nuclear and cytosolic fractions using SLAM-seq. The [S1 kinetics](https://doi.org/10.1371/journal.pcbi.1012059.s003) and [S3 annotation](https://doi.org/10.1371/journal.pcbi.1012059.s005) are joined by the complete 3′ UTR ID. [Mappings](release/muller_mapping.csv) retain all annotation rows for target IDs, including the QTRTD1 alias for QTRT2. Multiple gene IDs or conflicting names make a mapping ambiguous. Duplicate kinetics IDs are counted separately and cannot be scored.

[Selected kinetics](release/muller_kinetics.csv) retain both replicates, source averages, rates in min⁻¹, half-lives in minutes, positional coverage and reliability flags. [Coverage](release/coverage.csv) shows two uniquely mapped IDs per gene, one with a kinetics row and one without. Neither available row has the nuclear or joint reliability flag set. No rate from these rows is used to fit or score the model.

Nuclear removal in the study combines export and nuclear degradation. Its equivalent half-life is ln(2)/(export + nuclear degradation), while the corresponding mean residence is 1/(export + nuclear degradation). The measurement cannot separate the two processes. Cytosolic half-life is a separate quantity.

The paper reports 8,119 UTRs, with 1,297 reliable nuclear estimates and 251 reliable in both compartments. It also describes 10,150 selected peaks, with 261 nuclear-reliable and 51 jointly reliable peaks. The supplied S1 file contains 9,852 data rows and S3 contains 57,840 mapping rows. These counts describe different objects and should not be substituted for the paper's reported denominators.

The source's “Average” half-life corresponds to ln(2) divided by the mean replicate rate. The frozen design calls for the arithmetic mean of replicate half-lives, so the release retains both values and adds that mean explicitly. S1 repeats the header “Mean Read Coverage Nucleus Sample 2” at columns 15 and 17. Coverage columns are retained by position without assigning an unverified meaning to the repeated header.

## Fuchs elongation

[Fuchs et al.](https://doi.org/10.1186/gb-2014-15-5-r69) measured transcription elongation in HeLa using a transcription-release time course. [Additional file 4](https://static-content.springer.com/esm/art%3A10.1186%2Fgb-2014-15-5-r69/MediaObjects/13059_2014_3263_MOESM4_ESM.xlsx) contains velocities and confidence intervals in kb/min. The extractor checks names and the representative RefSeq accessions, retaining candidate rows and checking transcript-name consistency. [The output](release/fuchs_rates.csv) contains its header only because neither gene matched.

The study selected genes longer than 25 kb and required sufficient positive intron bins and a confidence interval within ±0.5 kb/min. The pinned QTRT1 span is below that length threshold. QTRT2 exceeds it, but length alone does not establish inclusion or a measured velocity. Neither gene receives an elongation score.
