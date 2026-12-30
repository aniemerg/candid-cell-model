# Human-GEM supply in the shared HeLa cell

This study changes extracellular leucine and follows the same living culture through withdrawal and recovery. An interval linear program selects a stoichiometric supply plan. At every host rate evaluation the current bath, intracellular stocks, catalytic capacity and ATP budget constrain synthesis. Realized synthesis changes subsequent abundance, turnover, energy use and growth. The resulting trajectories are conditional calculations.

## Run locally

From the `human-gem-hela` worktree root, use the existing scientific Python environment. The bundled data suffice for simulation without a network connection. Keep one run at a time.

```sh
export PYTHONPATH=src:. PYTHONDONTWRITEBYTECODE=1
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 MKL_NUM_THREADS=1
py=../sc03/.venv/bin/python
out=$(mktemp -d)
"$py" -B -m runs.hela_gem --output "$out/matched"
```

[Integration notes](../../../runs/hela_gem/README.md) give the portable named boundary, the original host terms it replaces, the merge procedure and commands to replay four decisions without running the host. [Saved trajectories](results/matched/trajectory.csv), [coarse control](results/matched/coarse.csv), [feed history](results/matched/feeds.csv) and [actual exchanges](results/matched/materials.csv) share one time axis. Samples at a switch are just before the exchange. [Port examples](results/matched/port.csv) give rates just after it.

To restart the depleted cell independently and compare it with the supplied recovery arm, run the following in the same shell.

```sh
"$py" -B -m runs.hela_gem --protocol batch --hours 8 \
    --restart "$out/matched/before_refeed.json" --renew --output "$out/recovered"
cmp "$out/recovered/batch.json" "$out/matched/refed.json"
```

For the complete, slower serial study, run `"$py" -B -m calibration.hela.human_gem --output "$out/study"`. The optional `--section` argument selects individual protocols. Run `matched` before `ledgers` in the same output directory. Use `"$py" -B -m calibration.hela.human_gem.view --input "$out/study"` to generate a local HTML plot from the complete study. The stored example at this checkpoint includes the matched, uninterrupted, finite-bath and measured comparisons.

## Controlled leucine switch

Start 50,000 live cells in 5/3 mL at 5 mM glucose, 2 mM glutamine, 0.8 mM leucine and 0 nM queuine. Oxygen is held at 0.2 mM. At hour 8, refresh the bath with or without leucine. Refresh again at hour 16, restoring leucine to one depleted branch from its saved state. All other inputs and the pre-switch histories match. The coarse cell has no leucine boundary, giving a single trajectory under these renewals.

| At 24 h | Fed | Withdrawn | Refed | Coarse |
| --- | ---: | ---: | ---: | ---: |
| Live cells | 73,507 | 53,980 | 63,513 | 74,118 |
| Million residues / live cell / s | 13.770 | 4.652 | 13.530 | 13.899 |
| Incorporated residues, nmol | 120.60 | 61.71 | 88.29 | 122.26 |
| Glucose consumed, nmol | 456.86 | 386.62 | 405.55 | 453.81 |
| Glutamine taken up, nmol | 67.63 | 65.22 | 64.54 | 77.82 |
| Lactate released, nmol | 831.13 | 618.11 | 699.06 | 829.96 |
| Oxygen consumed, nmol | 127.99 | 115.85 | 118.89 | 131.79 |
| ATP produced, nmol equivalents | 1,466.38 | 1,098.03 | 1,246.52 | 1,482.48 |
| Translation ATP, nmol equivalents | 482.38 | 246.83 | 353.16 | 489.05 |

All amounts are cumulative per well across medium changes. The split yields 98.3% of fed translation per cell after 8 h of recovery, with only 86.4% of the fed population. The [finite well](results/finite_bath.csv) also draws down leucine without a forced zero. Starting at 20 µM and one million cells/mL leaves 0.40 µM at 12 h. Both finite wells then receive 800 µM leucine.

The separate [uninterrupted batch](results/batch/comparison.json) retains its medium when restarted at 12 h. All 573 packed states matched exactly at hour 24 in this environment. [Original host output](reference/trajectory.csv) was saved before introducing the opt-in callback. The unmodified run with this callback absent reproduced its CSV and JSON byte for byte. Solver and rounding differences across environments are possible.

## Comparisons with measurements

The [reserved experiment](holdout/README.md) and [first prediction](holdout/first_prediction/) are retained separately. The current [methionine-incorporation proxy](results/bruhat.csv) has a mean absolute error of 8.47 percentage points across four lower leucine doses, versus 14.66 for the coarse host. At zero leucine the model gives 21.1% of control, the approximate bar height is 51.5%, and the paper describes about 60%. The [fixed-history budget](results/bruhat_budget.csv) could reach only 30.6% if every pending and newly retired leucine residue became usable immediately. This conditional bound changes if turnover, label incorporation, cell counts or other supplies change. No observation is imposed as a future rate. [Bruhat et al. 1997, Fig. 3A](https://doi.org/10.1074/jbc.272.28.17588)

Additional comparisons came after development. Under valine withdrawal the [leucine-pulse proxy](results/pawlowski_valine.csv) gives about 41% and 39% at 6 and 20 h, versus 22% and about 18% in [Pawlowski and Vaughan](https://doi.org/10.1083/jcb.52.2.409). [Medium exchange](results/soma_exchange.csv) misses the observed release of alanine, asparagine and proline and the uptake of glutamate. The [source notes](transport_data/README.md) explain why signs and ratios are more useful here than absolute concentrations.

## Network and assumptions

The [pinned input](network.json) is a derived subset of [Human-GEM v2.2.0](https://github.com/SysBioChalmers/Human-GEM/releases/tag/v2.2.0), revision `142eb12c093b8c713967de3b3699e7a6d9196f13`, from the Human-GEM contributors under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Cite [Robinson et al. 2020](https://doi.org/10.1126/scisignal.aaz1482). [Extraction](extract_network.py) verifies the MAT SHA-256, retains the signed columns, IDs, bounds, compartmental formulas, charges and gene rules, and adds gene symbols. Rebuild with `"$py" -B -m calibration.hela.human_gem.extract_network --mat /path/to/Human-GEM.mat --out "$out/network.json"`. [Routes](../../../runs/hela_gem/routes.py) encode the signed choices. [Network compilation](../../../runs/hela_gem/network.py) specializes two lipid class joins to C16 equivalents and applies common cytosolic pyrophosphate hydrolysis.

The [coverage table](results/coverage.json) identifies 219 selected reactions of 12,677 in the source. Of those, 175 carry above 10⁻⁶ pmol gross in at least one matched arm. A missing reaction is unassessed here. [Reaction extents](results/reactions.csv), [path endpoints](results/path_endpoints.csv), [active capacities](results/capacities.csv) and [unique owners](results/site_owners.csv) distinguish selected reactions from rate assignments. Source fluxes in mmol/g dry weight/h multiply by an assumed 400 pg dry mass for fmol/cell/h. This is separate from the 250 pg protein budget.

- [Residues](residues/README.md) and [mRNA](residues/TRANSCRIPTS.md) use 9,421 representative MANE matches and separate synthesis and turnover weights. Retired chains release usable residues only after processing. The assumed recovery fraction is 80%. [Ribosomal and mitochondrial templates](structural_data/README.md) have separate evidence.
- [Free amino acids and exchange](transport_data/README.md), [enzymes](kinetic_data/README.md), [nucleotides](nucleotide_data/README.md) and [choline](choline_data/README.md) document sources, assay transfers, assumed fractions and uncertainties. The [policy](../../../runs/hela_gem/material.py) collects adjustable choices. An enzyme can constrain several reactions while its protein owner synthesizes and degrades it once.
- [Balance residuals](results/matched/balances.csv) reconcile substrate use, incorporation, mortality, carbon, adenylates, respiratory credits and growth costs against live states. These identities cover the modeled interfaces. They do not establish complete carbon or nitrogen closure for the human cell.

## What remains open

The most informative missing measurements are gross tracer exchange, intracellular labeling and turnover under the same starvation and recovery protocol. The model has a common translation scale, an assumed immediate nonproteasomal contribution and no explicit stress-dependent reprogramming of synthesis or degradation. Oxidative ribose supply, cytosolic serine-to-formyl transfer, the fraction of local fatty acid synthesis and background ATP reassignment are scenarios. Buffer ions, folates, excess reduced cofactors, some carbon products, lipid composition, serum supplies and gas transfer remain open. Paying for a genome equivalent, membrane expansion and RNA per gross birth does not predict cell-cycle timing or establish successful division.
