# SEC signal in exponentially growing HeLa CCL2

No replicate had enough fraction coverage to score the frozen TGT forecasts. Both chains had at least two distinct peptide identities per replicate, but the selected signal covered only 1–7 of 70 fractions. The three runs contributed no shared measured fraction in the pair-sized window, so their overlap values are blank. [Frozen rules](../frozen/asynchronous.md) · [Coverage and forecast scores](rosenberger2026/scores.csv) · [Pair-window overlap](rosenberger2026/pair_window_overlap.csv).

| CCL2 replicate | QTRT1 measured above / below midpoint | QTRT1 share of detected signal above midpoint | QTRT2 measured above / below midpoint | QTRT2 share of detected signal above midpoint |
|---|---:|---:|---:|---:|
| 1 | 1 / 6 | 2.28% | 6 / 1 | 36.22% |
| 2 | 0 / 6 | 0% | 0 / 1 | 0% |
| 3 | 0 / 7 | 0% | 3 / 4 | 18.84% |

A zero share here means that all detected signal in that replicate was on the low-mass side. Fractions with no positive measurement remain blank in the profiles. The 64.178 kDa midpoint divides each run after fraction 50. Moving the boundary by one fraction either way leaves these detected-signal shares unchanged. The nominal pair-sized window spans fractions 46–49. QTRT1 had no positive detection in that window. QTRT2 had two measured fractions there in replicates 1 and 3, accounting for 10.94% and 14.57% of its detected signal. [Regional shares and support counts](rosenberger2026/shares.csv) · [Fraction profiles](rosenberger2026/profiles.csv).

Requiring q ≤ 0.01 with the same selected peptides leaves their detected quantities and coverage unchanged. Including all peptides changes the QTRT1 replicate 1 midpoint share to 1.85% and the QTRT2 replicate 3 share to 22.09%. Giving each selected peptide equal weight yields 1.07%, 36.73% and 12.58% for the three gene-replicate observations with midpoint signal on both sides. The corresponding ranges across individual peptides are 0–3.22%, 20.76–49.88% and 0–37.75%. Each fraction of detected signal uses its own chain and replicate denominator. These results describe soluble chromatographic size under the extraction conditions. They provide no direct measurement of active TGT or of the fraction paired in the living cell. [Peptide selection](rosenberger2026/peptides.csv) · [Regional sensitivities](rosenberger2026/shares.csv) · [Rosenberger et al.](https://doi.org/10.1038/s44320-026-00228-3).

The [input manifest](rosenberger_inputs/source.json) accounts for all 210 calibrated CCL2 runs in the report. Only 58 QTRT1 and 23 QTRT2 rows have positive quantities at those run IDs. Another 23 CCL2 rows from a different acquisition date lack a match in the published map. They stay excluded, along with unfractionated samples and the other condition. No fraction received a substitute size based on a similar filename. The unnormalized within-profile calculation follows the [prespecified input rule](../frozen/asynchronous-columns.md). It omits the authors' subsequent cross-run SECAT normalization.

## Reproduce

From the HeLa checkout root, use the compact extracted input and a fresh destination. The input includes the authors' apparent masses in kDa and opaque peptide and precursor tags. The analysis uses the primary Spectronaut quantities and preserves the three replicates. The [summary](rosenberger2026/summary.json) records hashes of the two inputs and the frozen forecast.

```sh
python3 -B calibration/hela/qtrt_integration/assembly/growing.py \
  calibration/hela/qtrt_integration/assembly/rosenberger_inputs \
  /path/to/new-output
```

To regenerate the compact input from [Zenodo](https://zenodo.org/records/19733975), supply the original 2.67 GB `raw.tgz` file. The extractor verifies its SHA-256, reads only the two named size-separation tables and saves no peptide sequences.

```sh
python3 -B calibration/hela/qtrt_integration/assembly/spectronaut.py \
  /path/to/raw.tgz /path/to/new-input
```
