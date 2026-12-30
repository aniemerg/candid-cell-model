# How well does this cell match HeLa?

The scorecard below belongs to the preserved HeLa checkpoint. See the [unified run](unified/README.md) for the expanded model and its matched controls.

**[Open the offline scorecard](scorecard/index.html)** · [Compare one shared cell across studies](scorecard/index.html#shared/singh_ratio) · [Run the cell](../../runs/hela/README.md) · [All errors](scorecard/scores.csv) · [Matched observations](scorecard/paired_points.csv)

A single parameter set captures much of the response to changing glucose and oxygen. Its largest failures are informative. It cannot reproduce the reported late loss of low-glucose CCL-2 cells under constant counting efficiency. It also struggles to explain rapid early queuine incorporation and the later amounts in the medium with the same delivery law. Use the shared cell to expose these conflicts. Use study-specific runs to see which assumptions matter.

This local `hela-sc03` branch starts from `4b6090449`. It exercises a reduced, physically scaled model. Whole-catalogue assembly and general whole-cell accuracy remain open. It is independent of the neighboring covert-human-cell project.

![Measured and simulated HeLa responses across the Zhang, Hung, Singh and CCL-2 experiments](overview.png)

[Figure data](scorecard/paired_points.csv) · [Plot code](tools/overview.py) · [Sources and extraction notes](data/)

## Read the evidence

There are **171 comparisons** linked to 43 source URLs. The count includes overlapping series, conditional comparisons and alternative summaries of the same data. The five groups cover queuine and decoding (64), oxygen and survival (31), RNA and proteins (30), energy and exchange (24) and growth and size (22). A global percentage would count some measurements repeatedly and let large molecular panels outweigh cell behavior.

- **All experiments** shows the earlier reference and the corresponding revision or alternative. Look at the units and comparator in each row. **84 scores across 23 assays** have current cell simulations, individual measurements, residuals and CSV export. The remaining 87 are recorded comparisons, including large external datasets, omitted trajectories and simpler submodels.
- **One shared cell** pairs **61 scores across 17 assays**. Each pair uses the same observed values, masks, units and scoring law. The study column is the study-specific simulation. The shared column uses [one configuration](../../runs/hela/shared.py) across protocols. Measured starting states, inoculum, medium, genotype and experimental interventions still differ. The hypoxia program uses expression data as an input. Paired comparisons are retrospective. The evidence label refers to the original experiment.
- **Stage** distinguishes transfer to another condition or dataset (38), internal holdout (10), development (87) and conditional interpretation (36). A transfer can share a study, a preprocessing choice or a known qualitative result. The [initial plan](plan.md), [frozen forecasts](frozen/), [source notes](data/) and [later results](outputs/) preserve that history. Some early source notes describe the state before numerical release. Read the final score note and any corrections with them.
- **Error** is lower when the model is closer. Mean absolute error (MAE) in a fraction of 0.05 is five percentage points. A log₂ error of one is a twofold discrepancy. The original statistic stays attached to every row. Hollow measured starts or anchors are unscored. Missing peaks stay unknown. Displayed near ties use 0.5% of the larger error solely for browsing.
- **Sensitivity** shows what happens to the difference in MAE when omitting one observation or one entire displayed series, without refitting. Where all scored points have explicit reading ranges, each marker is varied within its range with a common value for both models. The extrema of the difference of absolute errors occur at interval ends, including after a monotone log transformation. This conservative range does not use sample SD or SEM as a confidence interval. See the [calculation](tools/sensitivity.py) and [paired results](scorecard/paired_sensitivity.csv).

## Findings that changed the model

Across the [61 paired scores](scorecard/paired.csv), the shared configuration had **lower error on 21, higher error on 32 and eight near ties** using the display threshold above. The same observations sometimes contribute several scores. Treat these counts as a guide to the tables. The largest practical gain in the fed glucose comparison coincided with worse agreement on early tRNA modification in the same cell. A clean run of both sets of simulations reproduced all 18 saved table and replay files byte for byte in the local environment.

| Measured response | Earlier comparison | What changed | What remains unresolved |
|---|---|---|---|
| [Jin, glucose and lactate responses to PGK1 perturbation](https://doi.org/10.1074/jbc.RA119.012312) | 22 relative effects, ratio MAE 0.590 | Explicit lower glycolysis, PGK capacity and storage brought the study-specific error to 0.0497. The shared cell gives 0.0500. | [Absolute amounts](outputs/pgk_transfer/metrics.csv) are harder. Shared MAE is 2.06 µmol per million cells over 12 measurements. The perturbation size is supplied. |
| [Singh, live counts at 72 h](https://doi.org/10.1038/s41388-019-0975-3) | 1 and 5 mM vs 25 mM, study error 0.622 log₂ | Treat an imaging slope as net growth, restore basal loss once and make part of biosynthetic demand glucose sensitive. Shared error is 0.202 log₂. | Predicted ratios 0.364 and 0.650 compare with 0.384 and 0.519. Two contrasts share one denominator. [Seeding and medium assumptions](data/live_transfer/) matter. This revision followed the release. |
| [Chachami, 48 h hypoxic protein response](https://doi.org/10.1074/mcp.RA119.001401) | Oxygen alone gave 0.502 log₂ MAE on 23 targets. | A [separate RNA response](data/hypoxia/) with changing synthesis, turnover and dilution gave 0.286 in the study model and 0.281 in the shared cell. | These are relative protein measurements. In [Liu’s medium measurements](https://doi.org/10.3390/ijms23020989), the shared lactate ratio is 1.88 vs 1.94 measured, while glucose is 2.43 vs 1.75. |
| [Levy, PI staining at 48 h](https://doi.org/10.1038/s41467-024-48386-y) | Count-derived loss gave 0.136 fraction MAE. | [Earlier staining](https://doi.org/10.1074/jbc.M113.490581) informed a separate loss term. Error fell to 0.0475 in the study model and 0.0548 in the shared cell. | Staining of retained events depends on clearance. The same law fails on the late CCL-2 decline below. |
| [MitoCoP, intrinsic protein loss](https://doi.org/10.1016/j.cmet.2021.11.001) | Whole-cell rates gave 1.842 log₂ MAE on seven named targets. | A mitochondrial scale estimated on a disjoint set reduced the [connected-cell error](outputs/working_stocks/metrics.csv) to 0.879. | This scale is conditional on assay and compartment. It gives no active fraction. |
| [Guo, ribosome footprints](https://doi.org/10.1038/nature09267) | 8,124 matched shares, centered median absolute error 1.429 log₂ | Accounting for residence time and coding length gave [0.807](outputs/footprints/guo_scores.csv). | Relative footprints do not identify absolute elongation speed. The [faster alternative](outputs/runoff/velocity.csv) worsened an independent speed comparison. |

Across thousands of proteins the abundance calibration was mixed. On [two separately withheld source columns](data/abundance/) the mass-scaled estimate gave median absolute log₂ errors of 0.833 vs 0.840 for BJ17 and 1.014 vs 0.947 for MO21. Keep both [raw and composition-adjusted comparisons](outputs/abundance/transfer.csv). In [single-cell dry mass](https://doi.org/10.1073/pnas.2002152117), the [size-dependent law](outputs/growth/transfer.csv) reduced division-time error from 3.19 to 2.51 h on 37 cells. That experiment conditions on early mass and runs separately from the continuous culture.

### Does the glucose response depend on the assumed well?

I repeated the three 72 h arms under six conditions. In addition to the central well, I changed one assumption at a time to 10 mL, 10,000 starting cells, 200,000 starting cells, 4 mM glutamine or 1 mM pyruvate. The shared cell's log₂ MAE on the two glucose ratios ranged from **0.173 to 0.376**, against **0.566 to 0.708** for the earlier study model. The absolute fold errors fell in all six conditions too.

To isolate the change, I disabled just the glucose limit on biosynthetic demand in the shared cell. Under the central conditions, that raised ratio error from 0.202 to 0.522. All six comparisons favored the limit, even allowing ±0.2 fold for each bar while varying the common 25 mM denominator consistently. These scenarios reuse the same three measured bars. They support retaining the glucose limit provisionally. They cannot establish how a transporter controls biosynthesis. [Simulation and reading calculation](tools/feeding_sensitivity.py) · [Result table](outputs/feeding_sensitivity/scores.csv) · [Well histories](outputs/feeding_sensitivity/profiles.csv)

### A limit on viable-cell loss

In [CCL-2 M2](https://doi.org/10.3390/sci7030105) the counts read about 440,000 and 53,600 cells/mL at 72 and 96 h. If they represent live cells measured consistently in continuous culture, a 24 h decline to 12.2% requires a mean loss rate of **at least 0.0877/h**. Gross proliferation is nonnegative. The PI-calibrated hazard can never exceed 0.0336/h. Even at maximum loss throughout, the final count must be at least **196,447 cells/mL**. Allowing ±3,000 for reading both bars leaves a minimum of 195,108 against an observed upper end of 56,600.

I also restarted the calculation at the measured 72 h count. Setting the initial glucose to zero and the stress response to its maximum still left about 196,573 cells/mL at 96 h. The bound holds for any glucose trajectory under that law. Possible explanations include different counting or recovery, a medium intervention, or additional loss. The count-derived rate had already used this decline. Reusing it as evidence would be circular. [Derivation and 24 h scenarios](tools/count_bound.py) · [Bounds for six laws](outputs/count_bound/interval.csv) · [Simulated sensitivities](outputs/count_bound/profiles.csv)

A different failure concerns [prior glucose exposure](https://doi.org/10.1111/febs.12864). At the same 5 mM assay concentration, lactate production after 2.5 vs 25 mM conditioning rose from 11 to 28 nmol/min/mg. The [matched reversible carrier](outputs/conditioning/points.csv) predicted a ratio of 0.728, opposite to 2.55 observed. Changing glucose affinity alone is insufficient. Both numbers and qualitative direction were known during this analysis.

### What the queuine experiments identify

The original two-family retrospective pilot used three curves for fitting and reserved the entire 10 nM Asn trajectory. Its shared TGT error was 0.0769 on nine post-dose points, compared with 0.2569 pooled and 0.1810 for separate rates. A faster Asp competitor gave 0.0722. Its small advantage depended on one sample. The first pilot and decoder run remain separate from the connected model.

1. The extension uses [Zhang S2 and S3](data/zhang/), including the former challenge, as development data. [Omitting whole trajectories](outputs/accessibility/omitted_summary.csv) favored different accessible pools for fraction error, 0.0839 to 0.0558. Half-time MAE worsened from 0.172 to 0.199 h. In the connected cell the study-specific 10 nM Asn error is 0.0607, while common kinetics give 0.1403.
2. **Free base q bypasses QNG1.** For nucleoside Q, the [first archived forecast](frozen/nucleoside/settings.json) predicted 147.3 pmol Q-5′MP in QNG1-deficient HeLa at 24 h against [256.6 pmol in Hung Fig. 4I](data/hung/). The direction was known before reading the magnitude. The 543,243-cell effective inoculum and 0.434/h phosphorylation estimate were then derived together from the knockout under specific assumptions. [Transfer to the connected model](outputs/q_salvage/points.csv) gives 227.4 pmol under those kinetics and only 56.8 pmol with common kinetics. Neither is a new holdout.
3. [Testing transport and conversion together](outputs/q_specific/overview.csv) raises q entry per SLC35F2 chain by 75% while preserving Q capacity. Adding the knockout-based conversion law improves early four-family MAE from 0.0853 to 0.0477. At 48 h the Q-supplied medium error rises from 9.61 to 71.57 pmol. Faster q entry alone gives 0.0467 and 9.41, but worsens q-exposed intracellular amounts from 0.296 to 0.734 pmol. Keep these as alternatives.
4. [Burtnyak S9 and S10](data/transport/) expose a mismatch that a shared recovery multiplier cannot remove. At 25 nM q, the WT/knockout medium ratio is about 0.063 against 0.910 predicted. Applying the same clearance to an [unobserved reservoir](outputs/q_exit/overview.csv) can reduce that discrepancy. The most extreme fast case needs 78% of the input in that reservoir and worsens the higher-dose ratios. No chemical sink has been established.
5. At that dose the difference after subtracting matched cytosol signals is **21.1 pmol** as plotted. At the central simulated count the surviving tRNAs could carry at most 4.58, 9.39 or 15.42 pmol across three abundance scenarios, even granting every mark to WT. A larger cell count can reverse this inference. [Inventory bound](outputs/q_inventory/bounds.csv) · [Assumptions](outputs/q_inventory/basis.json). Unmeasured forms, removed cells and measurement losses remain possible.
6. For [Langgut’s fresh-medium experiment](https://doi.org/10.1093/nar/23.13.2488), a transient carrier and TGT response adjusted on the 21% O₂ arm reduced [7% O₂ free q error](outputs/q_transient/metrics.csv) from 658 to 147 nM and occupancy error from 0.172 to 0.0456. The data were already visible. Fresh-medium timing is an intervention-specific hypothesis. It does not explain the aged medium measurements.

#### Can uptake alone explain the fastest Asn change?

In [Zhang S2D](data/zhang/measurements.csv), the 10 nM Asn fraction rises from 0.324 to 0.970 between 3 and 4 h. Start at the **observed** 3 h value, give Asn every active enzyme, saturate the free base and suppress renewal. For fixed total Asn tRNA T, with K equal to the RNA saturation constant divided by the Asn preference, the required integrated capacity is at least T(f₄ − f₃) + K ln[(1 − f₃)/(1 − f₄)]. This follows by integrating the exchange law as unmodified substrate runs out.

The shared cell requires **3.890 µM** of integrated capacity (3.871 at the favorable limits of figure reading). Its active TGT supplies **2.990 µM**, enough to reach at most 0.934. Pairing every possible QTRT1/QTRT2 chain would supply 3.918 µM and reach 0.97045, barely enough even under these ideal conditions. Halving the integration spacing to 30 seconds and tightening the solver tolerance tenfold leaves these rounded values unchanged. The ordinary continuous simulation reaches only 0.237 at 4 h. Uptake alone cannot close the local gap with these enzyme trajectories and this exchange law. The calculation cannot distinguish altered binding, faster turnover per enzyme, different active abundance or biological variation in the assay. [Derivation](outputs/q_jump/basis.json) · [Five scenarios](outputs/q_jump/capacity.csv) · [Calculation](tools/q_jump.py)

**The most informative next observation for the first pilot is free cytosolic q at 4 h after 10 nM q in the same preparation.** The two pilot fits predict 0.240 and 0.986 µM. In the separate 48 h experiment, matched viable counts and recovery would decide how much weight to give the inventory discrepancy.

## Numerical and measurement sensitivity

All 61 paired comparisons retained their ordering when the relative tolerance went from 2 × 10⁻⁷ to 2 × 10⁻⁸. The largest change in a fraction MAE was 3.3 × 10⁻⁷. The largest study-specific carbon residual at sampled times fell from 6.32 to 0.447 pmol, and the shared cell's from 0.674 to 0.0814 pmol. Some depleted pools reached tiny negative values. The minimum reported shared energy pool changed from −1.12 × 10⁻⁸ to −8.24 × 10⁻¹⁰ fmol. [Per-score changes](outputs/refinement/scores.csv) · [Balance extremes](outputs/refinement/balances.csv) · [Run identifiers and versions](outputs/refinement/basis.json)

The [paired sensitivity table](scorecard/paired_sensitivity.csv) gives a different answer to a different question. For the 10 nM Asn curve, dropping any one point leaves the shared model's error 0.022–0.091 higher. For the relative PGK response, dropping a whole series can reverse a difference of 0.00034. Its ranking also changes within the figure-reading range. Treat the latter as a tie. A small change in PI staining error can also reverse on omission of one glucose condition.

## Reproduce or extend

From the root of this checkout with Python 3.12+, NumPy and SciPy, use the existing sibling environment or an equivalent interpreter.

```sh
export PYTHONPATH=src:.
py=../sc03/.venv/bin/python
out=$(mktemp -d)

"$py" -B -m calibration.hela --list
"$py" -B -m calibration.hela --output "$out/saved"
"$py" -B -m calibration.hela --live pulse fresh --set pulse=renewal --output "$out/alternative"
"$py" -B -m calibration.hela --shared feeding salvage --output "$out/shared"
"$py" -B -m calibration.hela --compare --output "$out/default"
"$py" -B -m calibration.hela --compare --rtol 2e-8 --tables-only --output "$out/tight"
"$py" -B -m calibration.hela.tools.refinement "$out/default" "$out/tight" --output "$out/numerics"
"$py" -B -m calibration.hela.tools.feeding_sensitivity "$out/feeding"
"$py" -B -m calibration.hela.tools.count_bound "$out/counts"
"$py" -B -m calibration.hela.tools.q_inventory "$out/inventory"
"$py" -B -m calibration.hela.tools.q_jump "$out/jump"
echo "$out"
```

The saved display command reads the saved simulations and checks input fingerprints. `--live` alone simulates all study scenarios. `--shared` alone simulates all supported common-cell protocols. `--compare` runs both, pairs them and generates the offline HTML. The experiment protocols use local data. Re-extraction from original papers is separate and may require the source-specific packages listed in the data notes. The historical modules can write their own output directories. Preserve the frozen files and use fresh destinations for new work.

The figure can be redrawn with `python -m calibration.hela.tools.overview` in an environment with Matplotlib. It reads the saved paired points and the count-bound result.

[Scores](scorecard/scores.csv) link each archived comparison to a measurement, source, script and result table. [Current scores](scorecard/current.csv) and [points](scorecard/points.csv) include only the selected simulations. [Paired errors](scorecard/paired.csv) always subtract the study simulation from the shared result. [Crossings](scorecard/crossings.csv) interpolate only observed brackets. [Balances](scorecard/balances.csv) and [numerical refinement](outputs/refinement/) report numerical behavior separately from biological errors.

To add an assay, preserve the measurements and any pre-release predictions separately, register a matched row in the appropriate `panel_*.py`, and supply a `replay_*.py` function returning measured values, reference predictions, current predictions and a scoring mask. Register its scenarios in [the CLI](__main__.py). Add it to `SHARED` only when it can consume the common configuration with explicit experimental inputs. The replay rejects duplicated point keys, changes to reference errors or unmatched counts, and refuses to pair different observation masks.
