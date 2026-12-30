# Human-GEM supply in the shared HeLa cell

The default experiment uses the **complete Human-GEM v2.2.0 reconstruction** in a living HeLa model derived from `e0cedf0c5`. Select [the 24-hour trajectories](results/response.html) or [explore all 12,677 reactions](results/reactions.html) offline. The model changes leucine in the medium and calculates supply, protein production, turnover, ATP use and growth together. These are conditional simulations of an average cell.

## Saved analysis checkpoint

The local `human-gem-hela` branch is paused before integration. [Endpoint totals](results/matched/summary.json), [time courses](results/matched/trajectory.csv), [medium balances](results/matched/full_exchanges.csv) and [reaction extents](results/matched/full_reactions.csv) come from the same matched experiment. Start with [the run parameters](results/matched/parameters.json) and [coverage by arm](results/matched/full_coverage.json) when comparing another analysis to these data. The input model and results are in Git. Neither viewer needs a server or the scratch directory.

The saved full-network study covers the matched arms, reaction ledgers, single-state perturbations, the smaller-network control, the continuous batch and restart, the five leucine doses, the finite bath and conditional flux ranges. [Earlier exchange and valine results](reference/projection_219/) are preserved from the 219-reaction version at `c55132359`. The current [projection control](results/projection/) uses 223 kinetic columns.

Additional sections are available in [the study driver](__main__.py). The broader sensitivity, intervention, rerouting, CD98 maturation and other assay series were left out of this checkpoint. In particular, the sensitivity of the full trajectories to the two-hour route selection interval is still open. For further numerical analysis, run `--section sensitivity` first. The [CD98 option](genome_data/glycans/CD98.md) is implemented but has no completed trajectory here.

## Run locally

From the `human-gem-hela` worktree root, use the scientific Python environment specified for this checkpoint. All simulation data are bundled. The commands use one numerical thread. Execute them serially.

```sh
export PYTHONPATH=src:. PYTHONDONTWRITEBYTECODE=1
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 MKL_NUM_THREADS=1
py=../sc03/.venv/bin/python
out=$(mktemp -d)
"$py" -B -m runs.hela_gem --output "$out/matched"
"$py" -B -m calibration.hela.human_gem.view --input "$out"
"$py" -B -m calibration.hela.human_gem.reaction_view --input "$out"
```

The first command runs one matched experiment. The other commands make the two local HTML views. [Integration notes](../../../runs/hela_gem/README.md) show the two host changes, the standalone solver boundary and how to replay four decisions without running HeLa. Use [port.csv](results/matched/port.csv) for the compact example and [boundary.json](results/matched/boundary.json) for exact inputs, enzyme budgets and outputs. The [trajectories](results/matched/trajectory.csv) include pre-change samples and [windows.csv](results/matched/windows.csv) reports decisions just after a switch. [Feeds](results/matched/feeds.csv), [materials](results/matched/materials.csv) and the [coarse control](results/matched/coarse.csv) share the time axis.

Restart the same depleted population from disk with a fresh, complete bath. The last command compares the new ending state with the refed arm.

```sh
"$py" -B -m runs.hela_gem --protocol batch --hours 8 \
    --restart "$out/matched/before_refeed.json" --renew --output "$out/recovered"
cmp "$out/recovered/batch.json" "$out/matched/refed.json"
```

The renewed restart reproduced the saved refed ending state byte for byte on this machine. Replaying the four decisions through the [portable interface](../../../runs/hela_gem/README.md#two-interfaces) also reproduced `port.csv`, `budgets.csv` and `boundary.json` exactly. The runs used Python 3.13.3, NumPy 2.5.5 and SciPy 1.18.1 on Apple silicon.

To reproduce the set of study sections saved here, use this command in place of the single matched experiment and run both view commands on `"$out/study"`.

```sh
"$py" -B -m calibration.hela.human_gem --output "$out/study" \
    --section matched --section ledgers --section diagnostics --section projection \
    --section batch --section dose --section depletion --section variability
```

For the smaller-network comparison alone, run `"$py" -B -m runs.hela_gem --projection-only --output "$out/projection"` and regenerate the trajectory view. Omitting `--section` from the study command runs all available sections. The `ledgers`, `diagnostics`, `variability` and `rerouting` sections read a previously completed `matched` section at the same location.

## Controlled leucine switch

Start 50,000 live cells in 5/3 mL with 5 mM glucose, 2 mM glutamine, 0.8 mM free leucine and 0 nM queuine. Hold oxygen at 0.2 mM. At hour 8, renew the bath with or without free leucine. Refresh again at hour 16, restoring leucine to one depleted branch. All other inputs match, including serum albumin. Intracellular stocks, pending protein clearance and medium history survive restart. The coarse cell has no leucine boundary and gives one trajectory under these renewals.

| At 24 h | Fed | Withdrawn | Refed | Coarse |
| --- | ---: | ---: | ---: | ---: |
| Live cells | 72,277 | 53,764 | 62,915 | 74,118 |
| Million residues / live cell / s | 13.894 | 5.090 | 13.762 | 13.899 |
| Incorporated residues, nmol | 118.54 | 64.13 | 89.24 | 122.26 |
| Recovered residues, nmol | 43.41 | 40.83 | 41.01 | — |
| Free leucine taken up, nmol | 6.60 | 1.95 | 4.23 | — |
| Glucose consumed, nmol | 452.07 | 388.30 | 405.87 | 453.81 |
| Glutamine taken up, nmol | 67.44 | 65.64 | 64.63 | 77.82 |
| Lactate released, nmol | 821.22 | 624.36 | 700.78 | 829.96 |
| Oxygen consumed, nmol | 127.28 | 116.32 | 119.08 | 131.79 |
| ATP produced, nmol equivalents | 1,449.56 | 1,109.17 | 1,248.53 | 1,482.48 |
| Translation ATP, nmol equivalents | 474.16 | 256.50 | 356.95 | 489.05 |
| RNA synthesized, nmol bases | 4.919 | 2.903 | 3.827 | — |
| DNA supplied, nmol bases | 1.325 | 0.405 | 0.854 | — |
| PC made, nmol | 0.313 | 0.135 | 0.220 | — |

Amounts are cumulative per well across all feeds. A dash indicates that the host lacks an equivalent measurement. Immediately after withdrawal, leucine uptake falls from 4.30 to 0 fmol per live cell per hour while the same 1.491 fmol free pool supports translation. Within 30 min that pool falls to 0.214 fmol and translation to 6.70 million residues per second. Recovered protein supports continued synthesis, with leucyl-tRNA synthetase constrained at low free leucine. After eight hours of refeeding the per-cell rate returns to 99.0% of fed, but live counts reach 87.0% and cumulative incorporation reaches 75.3%. The [summary](results/matched/summary.json) contains endpoints and residuals.

### Consumption in a finite bath

The [finite-medium comparison](results/finite_bath.csv) starts 50,000 cells in 50 µL at 25 mM glucose and 4 mM glutamine. Cellular uptake reduces free leucine from 20 to 0.407 µM in 12 h, accounting for 979.67 pmol of the initial 1,000 pmol. At hour 12, translation was 5.77 million residues per cell per second in that well and 15.56 million in the 800 µM control. Both wells received complete medium at 12 h. After a further eight hours the initially limited well had 61,429 cells and the control had 71,426. This is a simulation of resource use without imposing zero concentration.

### What the larger model changes

Under the same three feed histories, the [projection-only calculation](results/projection/summary.json) retains host metabolism, amino acid uptake and charging, turnover, nucleotide supply and the selected membrane pathways. It lacks the additional full-network allocation. In continuous feeding it produced 120.59 nmol residues and 73,507 living cells. The full calculation produced 1.7% fewer residues over the day and ended with 1.7% fewer cells. At hour 24 the instantaneous rate per cell was 0.9% higher. Both models respond to leucine. Recovering the large response under the smaller model identifies the role of the depletion and charging equations shared by both.

The [single-state comparisons](results/genome_diagnostics.csv) change one assumption at the same fed hour-8 cell. With NPC1L1 unavailable, the modeled growth rate falls from 0.01795 to 0.00362 h⁻¹ while the protein rate stays at 13.19 million residues per second. The alternative DPM1–DPM3 route preserves activity without DPM2 under the working assumptions. Requiring the full ternary complex in that condition prevents the model from supplying the specified glycan composition. This also blocks the entire fixed-composition protein request, an extreme consequence of grouping. It cannot establish whether cells can tolerate underglycosylated chains.

### How much can the route vary?

The [conditional ranges](results/full_ranges.csv) allow different pathways at the fed hour-8 and depleted hour-16 states with current demand, host transfers and enzyme budgets fixed. At hour 8, MAR09802 carried 0.0544 fmol per live cell per hour, with feasible values from zero to 0.0686. Riboflavin uptake through MAR09143 stayed at 0.00668 to the displayed precision. Native exchange flux is negative for uptake. Each endpoint comes from a separate optimization. The [cost ceiling](results/full_ranges.json) is 101% of the selected route cost, which can exceed the minimum joint cost. These ranges describe possible instantaneous allocations and cannot be combined into a trajectory.

## Network coverage

[Human-GEM.mat](genome_data/Human-GEM.mat) is the unaltered [release at revision 142eb12](https://github.com/SysBioChalmers/Human-GEM/blob/142eb12c093b8c713967de3b3699e7a6d9196f13/model/Human-GEM.mat) by the Human-GEM contributors under [CC BY 4.0](genome_data/LICENSE.md). See [Robinson et al. 2020](https://doi.org/10.1126/scisignal.aaz1482). [Input and transformation notes](genome_data/README.md) give the digest, gene crosswalk, local restrictions, enzyme evidence and study-specific assumptions.

The model retains 8,349 metabolite rows, 12,677 source columns and 2,859 genes. It expands them into 35,787 directed catalyst choices and adds 51 host interfaces. An exchange can be closed because its compound is absent from the medium. The artificial biomass objective, a duplicate of already assigned work and internal reactions with nonzero formal charge residuals are restricted. Missing abundance remains uncertain. The full allocation uses effective site limits linked to current expression and shared across alternatives. The [gene table](results/genome_proteins.csv) links 1,952 measured or mapped genes to host stocks. The remaining 907 share an explicitly assumed fraction of the existing unassigned protein budget.

| Status in the matched experiment | Unique reaction IDs |
| --- | ---: |
| Above 10⁻⁶ pmol gross in at least one arm | 662 |
| No permitted direction or handled separately | 1,654 |
| No source or sink even after relaxing capacities | 3,840 |
| Unused kinetic alternatives | 39 |
| Other unused columns | 6,482 |

Of the 662 active IDs, 440 are beyond the kinetic routes and direct host records. The full allocation and the kinetic calculation can share a reaction and its catalyst. Adding the two counts would overstate coverage. [Full reaction table](results/matched/full_reactions.csv) gives both total gross extent and the included share computed in the full allocation. [Interval rates](results/matched/full_windows.csv) use integrated live cell-hours. [Catalysts](results/matched/full_catalysts.csv) include alternatives, borrowed rates, missing abundance and the clients served. [Coverage](results/matched/full_coverage.json) distinguishes activation, structural restrictions and unknown feasibility. No inference of enzyme absence follows from zero flux.

[The kinetic projection](network.json) is also generated from the same release. Its 223 original columns handle selected fast processes and ownership. [Extraction](extract_network.py) reproduces it with `"$py" -B -m calibration.hela.human_gem.extract_network --mat calibration/hela/human_gem/genome_data/Human-GEM.mat --out "$out/network.json"`. [Kinetic extents](results/reactions.csv), [path endpoints](results/path_endpoints.csv), [capacities](results/capacities.csv) and [site owners](results/site_owners.csv) refer to that projection. Another 38 IDs record host chemistry and medium exchanges. [The host mapping](../../../runs/hela_gem/host_flux.py) leaves individual ATP synthase turnover unresolved because the host estimates total respiratory yield.

## What drives the calculation

- [Residues](residues/README.md) and [mRNA](residues/TRANSCRIPTS.md) use 9,421 representative MANE matches and distinct synthesis and turnover weights. [Ribosomal and mitochondrial templates](structural_data/README.md) have separate evidence. Protein mass in the host is 225 pg assigned and 25 pg unassigned. Human-GEM fluxes in mmol/g dry weight/h multiply by a separate 400 pg dry mass estimate for fmol/cell/h.
- [Free amino acids](transport_data/README.md), [kinetics](kinetic_data/README.md), [nucleotides](nucleotide_data/README.md) and [choline](choline_data/README.md) set stock, transport, charging and precursor demands. A catalyst may limit several reactions while retaining one protein owner. The [policy](../../../runs/hela_gem/material.py) collects adjustable choices.
- The same dynamic calculation funds messenger and ribosomal RNA, other RNA, DNA, membrane expansion and repair, coenzyme supply and glycan transfer. Full-network routes are selected at two-hour intervals. All clients then compete for current stocks and capacities at each evaluation. A reaction vector selected for one client can be suboptimal when clients compete.
- Protein loss separates inactive chains pending proteasome clearance, immediate nonproteasomal processing and [induced bulk degradation](genome_data/autophagy/README.md). The assumed usable fraction of liberated residues is 80%. Neither dilution nor death releases material for reuse. [Serum albumin](genome_data/albumin/README.md) has its own lysosomal stock, hydrolysis cost and release path.
- [Combined medium balances](results/matched/full_exchanges.csv) compare all 54 modeled well and gas quantities with signed release exchange rates, grouping the interchangeable serum and formulated fatty acid supply. The largest absolute discrepancy across arms was 1.46 × 10⁻¹⁰ pmol. [Intracellular full-allocation balances](results/matched/full_balance.csv) closed within 9.10 × 10⁻¹² pmol. The largest absolute [host balance residual](results/matched/balances.csv) was 0.013 pmol of carbon. These checks apply to the specified interfaces. Generic lipid and protein groups still lack unique formulas.

## Comparisons with measurements

The [reserved experiment](holdout/README.md) and [first prediction](holdout/first_prediction/) are retained separately. Later comparisons are exploratory. No observation supplies a future growth, translation or uptake rate. The [original host output](reference/trajectory.csv) was saved before the opt-in changes. With the coupling absent, the 24-hour run reproduced both original files byte for byte in this environment.

The [uninterrupted batch](results/batch/comparison.json) retained its bath through a disk restart at hour 12, a routing boundary. All 668 packed states, the additional reaction throughput and structural products matched the continuous 24-hour run exactly in this environment. A different integrator, solver or interval can change pathway selection.

### Reserved leucine doses

[Bruhat et al., Figure 3A](https://doi.org/10.1074/jbc.272.28.17588) measured ³⁵S-methionine incorporation after 16 hours in DMEM/F12. The [working proxy](results/bruhat.csv) sums methionine incorporated across the well over hours 13–16. The [mean absolute error](results/bruhat_score.json) across the four lower doses was 8.38 percentage points, compared with 14.66 for the coarse host. The 420 µM reference is a shared denominator. The experiment was selected before tuning. Its values were visible during development.

| Free leucine, µM | Figure reading, % | Per well, % | Per live cell-hour, % | Coarse, % |
| ---: | ---: | ---: | ---: | ---: |
| 420 | 100.0 | 100.0 | 100.0 | 100.0 |
| 140 | 100.0 | 100.0 | 100.0 | 100.0 |
| 70 | 101.1 | 100.0 | 100.0 | 100.0 |
| 35 | 90.9 | 94.9 | 96.6 | 100.0 |
| 0 | 51.5 | 23.0 | 32.6 | 100.0 |

The largest discrepancy is at zero free leucine. The article also describes about 60% of control in its text. The [leucine budget](results/bruhat_budget.csv) accounts for 382.13 pmol incorporated, including 379.66 pmol recovered and 2.47 pmol from serum protein. The inferred requirement for the figure reading at the modeled composition is 856.99 pmol. Even granting all pending and retired leucine immediately, the simulated history supplies only enough for 33.3% of control. This conditional bound would change with cell counts, turnover, exogenous sources, composition or tracer interpretation. Treating net entry as isotope influx gives almost no label at zero leucine. Adding a borrowed self-exchange rate yields 21.0% and worsens agreement at intermediate doses. Gross exchange and intracellular labeling remain unresolved.

## What remains open

The model uses one aggregate translation response and estimates single-nutrient induction of protein clearance from broader starvation measurements. The isotope enrichment of intracellular methionine, residual serum nutrients, actual turnover and cell counts in the same challenge would help identify the source of disagreement. Relative enzyme activity, unknown protein assignments, intracellular pool accessibility, lipid composition, folate exchange, buffer ions, some respiratory yields and gas transfer remain approximate. The calculation pays for genome equivalents, membrane, cofactors and RNA per gross birth. Cell-cycle timing and successful cytokinesis remain unresolved.
