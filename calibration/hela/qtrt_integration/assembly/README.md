# Native HeLa QTRT assembly comparison

The [forecast and scoring rule](../frozen/assembly.md) were frozen at `cb2d02415` before reading the two accession records. All 65 fractions were eligible for both chains in both phases. The primary comparison uses double-thymidine-arrested early-S HeLa CCL2 as a proxy for the model's balanced culture. The second phase is early prometaphase. [Heusel et al., Cell Systems 2020](https://doi.org/10.1016/j.cels.2020.01.001).

| Interphase proxy | QTRT1 | QTRT2 |
|---|---:|---:|
| Signal in fractions 1–44, common midpoint | 58.06% | 68.72% |
| One-fraction boundary sensitivity, fractions 1–43 or 1–45 | 47.74–66.01% | 57.37–76.54% |
| Signal above twice each monomer's mass | 30.58% | 26.60% |
| Signal in the pair-sized window, fractions 40–42 | 27.95% | 30.08% |
| Direct model paired fraction | 61.08% | 75.36% |
| Folding model paired fraction | 60.92% | 75.16% |

Both variants overestimate both central midpoint shares. The equal-gene mean absolute errors are 4.83 percentage points for direct delivery and 4.65 for folding. The 0.18-point difference is small compared with moving the boundary by one fraction. Prometaphase midpoint shares are 58.90% and 76.75%. The pair-window overlap of the two normalized profiles is 27.95% in interphase and 31.03% in prometaphase. [Observed shares](heusel2020/observations.csv) · [Forecast errors](heusel2020/scores.csv).

The common midpoint is 64.178 kDa. The author peak analysis assigns QTRT1 peaks at 81.129 and 32.466 kDa and a QTRT2 peak at 90.969 kDa. All are below the applicable twofold-per-chain apex threshold. The QTRT2 cutoff is 93.426 kDa, above the nominal 90.761 kDa heterodimer. Only the later QTRT1 peak carries the authors' differential SEC flag. The peak table refers to joint feature detection and a separate phase contrast. The common-cutoff share is a soluble signal proxy. Identifying that signal with active 1:1 TGT would require evidence on partner identity, soluble recovery and catalytic activity. [Author peak annotations](heusel2020/peaks.csv) · [Fraction profiles](heusel2020/profiles.csv).

The calculation uses the common S2 calibration throughout. For the sizing check, S2 gives 43.22 kDa at the 44-kDa standard apex and 110.83 kDa at the 150-kDa standard apex. The six comparisons are recorded in the [summary](heusel2020/summary.json). S2 apex coverage begins at fraction 4 and ends at 62. Fractions earlier than a calibrated internal cutoff count on its high-mass side. [S2 calibration grid](heusel2020/calibration.csv) · [Author calibration standards](https://github.com/heuselm/SECexplorer_hela_cc/blob/master/prepareData.R#L16-L26).

## Reproduce

Use Python 3 with `openpyxl` and local copies of [Table S1](https://pmc-oa-opendata.s3.amazonaws.com/PMC7042714.1/mmc2.xlsx) and [Table S2](https://pmc-oa-opendata.s3.amazonaws.com/PMC7042714.1/mmc3.xlsx). The summary records the input file hashes. Run from the HeLa checkout root and use a fresh destination.

```sh
python3 -B calibration/hela/qtrt_integration/assembly/heusel.py \
  /path/to/mmc2.xlsx /path/to/mmc3.xlsx /path/to/new-output
```

The [growing HeLa CCL2 comparison](growing.md) uses three additional replicates. Coverage is insufficient for an assembly score.

## Which chain is scarcer?

The model starts with 1.234 QTRT1 per QTRT2. Directly paired counts in the [five development studies](../../data/abundance/README.md) have ratios 1.683, 0.670, 0.559, 0.598 and 1.403. Separate medians for two proteins need not preserve the median ratio. Both [previously released studies](../../outputs/abundance/transfer_focus.csv) have more QTRT1 than QTRT2 (1.11 and 1.32). Neither subunit is reliably scarcer in every preparation. This is a source of uncertainty in the simulated crossing time after a loading block.

The [ratio calculation](balance.csv) holds total chain count, dilution, turnover and assembly chemistry fixed, evaluating only the algebraic starting balance at each observed ratio. **None of the dynamic experiments uses a different preparation's starting stocks.** The estimated initial loss of pairs from folding ranges from 0.17% to 0.50%. This uses the modeled equal accessibility, and the same intrinsic loss before and after folding.

Write $A_i$ for accessible mature amounts, $F_i=A_i-E$ for free amounts, $b$ for the pairing coefficient and $L$ for complex loss plus dilution. The direct balance $bF_1F_2=LE$ gives

$$
\frac{\partial\log E}{\partial\log A_1}
=\frac{L+bF_2}{L+b(F_1+F_2)}\le1 .
$$

At the modeled counts this elasticity is 0.457 for QTRT1, versus 0.721 for QTRT2. Integrating the inequality over any decrease in accessible QTRT1 at fixed QTRT2 bounds the fractional loss of equilibrium enzyme by the fractional loss of available QTRT1. The assumed wait removes at most $(k_1+g)/(6+k_1+g)=0.574\%$ of the total QTRT1 from eligibility at balanced start. This bound holds across ratios. It does not constrain the dynamic lag after restoration.

From the checkout root, regenerate the calculation without changing the cell.

```sh
PYTHONPATH=src:. ../sc03/.venv/bin/python -B -m calibration.hela.qtrt_integration.abundance_balance /path/to/new.csv
```
