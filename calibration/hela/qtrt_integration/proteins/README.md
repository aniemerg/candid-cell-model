# Protein lifetime and labeling comparisons

## Gao control half-lives

The [Gao et al. preprint](https://doi.org/10.64898/2026.09.30.755414) describes two HeLa pulse-labeling experiments. The authors used KdeggeR to correct the measured loss of pre-existing light protein for proliferation inferred from the rate distribution. They averaged fitted half-lives across experiments. Compare their DMSO half-life in hours with the existing intrinsic whole-chain model, keeping this preprint separate from the training data. Vehicle exposure, the inferred growth correction and the lack of replicate intervals all limit transfer.

The [pinned workbook](https://pmc-oa-opendata.s3.amazonaws.com/PMC13648728.1/media-1.xlsx) has 3,814 vehicle entries with median 23.13 h, consistent with the published 23.1 h. Column C, row 3505 gives **38.64 h for QTRT2**. The existing estimate of 42.95 h is 11.2% long. The common median of 38.25 h is closer here than either the cell estimate or the raw development estimate of 48.24 h. [QTRT1 is absent](gao/coverage.csv). These [scores](gao/scores.csv) describe one subunit. Neither folding time nor complex stability is measured. Using the borrowed 24.67 h doubling time and the external QTRT2 rate would give an apparent loss half-time near 15.1 h, close to the 15.7 h used to choose the interruption. No rate was changed.

[Comparison rules](../frozen/whole-chain.md) were fixed after the [whole-chain forecast](../frozen/protein.csv) and before inspecting the table. Reproduce with Python 3 and openpyxl from the worktree root. Supply the downloaded workbook and a fresh directory.

```sh
python3 -B calibration/hela/qtrt_integration/proteins/control.py /path/to/media-1.xlsx /path/to/new-output
```

## Boisvert protein labeling

[Boisvert et al.](https://doi.org/10.1074/mcp.M111.011429) used pulse SILAC in HeLa cells. The [PRIDE deposition](https://proteomecentral.proteomexchange.org/ui?pxid=PXD003258-2) provides the [MaxQuant archive](https://ftp.ebi.ac.uk/pride-archive/2015/12/PXD003258/Mq.zip). The archive SHA-256 is `b5c215952b033d1d238d18ebb8c24984b240550f54e66208f6097542c45cc3ff`. The [frozen rules](../frozen/labels.md) and [mapping specification](../frozen/labels-schema.md) precede inspection of the targets. The [frozen lifetime comparison](../frozen/protein.md) remains unscored because the published Table S2 is unavailable.

### Run

From the worktree root, use a new output directory.

```sh
../sc03/.venv/bin/python -B calibration/hela/qtrt_integration/proteins/labels.py \
  /path/to/boisvert-Mq.zip /path/to/new-output
```

The script uses the standard library and checks the archive hash. It reads the protein groups, experimental design and evidence directly from the archive. It exports target identifiers and hashed sequence identifiers, never full sequences. The default forecasts come from the frozen `protein.csv`.

### Coverage and interpretation

- QTRT1 group 2814 lists Q9BXR0, B2RAR3 and B4DFM7. The frozen rule excludes distinct base accessions. Group 3059 is an additional ambiguous alias match involving USP14 and TGT and does not establish a QTRT1 identification.
- QTRT2 group 2290 lists QTRTD1 and Q9H974 with two unique sequences. Its time-only protein-group H/M ratios are absent at all six times. The counts at 27 and 48 h are one each. The time-only group estimates cannot be assigned to a compartment.
- Two evidence rows have usable H/M ratios, both in the second nuclear acquisition. At 27 h the ratio is 1.2341 and the labeled fraction is 0.55239246. At 48 h the ratio is 0.85551 and the fraction is 0.46106461. Each time has one sequence. Neither time meets the two-sequence requirement. Cytoplasmic and nucleolar ratios are absent. No gene or compartment receives a score.

The fraction-specific values come from raw unnormalized H/M ratios, transformed to H/(H+M). The script maps Cyto, Nuc and No raw files to cytoplasm, nucleus and nucleolus using the deposited experimental design. A trailing b denotes the second acquisition. The unmatched FMB prefix is excluded. The two single-sequence values are descriptive and do not support a comparison of model rates. There is no biological variance estimate.

For eligible times the script would compare the frozen rates with p × (1 − exp[−(k + μ)t]) for p equal to 1, 0.9 and 0.8. It would summarize a gene and fraction only with at least three distinct times, including one at or before 11 h and one at or after 27 h. Only the cytoplasmic comparison would enter an equal-gene summary. The model describes a whole-cell pool, and compartment exchange can affect these measurements.

The release contains coverage, time-only ratios, accepted fragments, exclusions, timepoints, conditional comparisons and scores. Empty values indicate unavailable measurements or scores.
