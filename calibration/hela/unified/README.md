# One runnable HeLa cell

Run `./scripts/run-unified` from the repository root after `uv sync`. It uses one numerical thread and prints the destination. Set `PYTHON` to select an existing interpreter with NumPy and SciPy. All kinetic inputs are in this checkout.

**Use the combined model for mechanism experiments.** Keep the earlier shared cell as the comparison for measured outcomes. Expanded chemistry made the already unexplained early Asn response slower. This is a conditional simulation with several effective supplies, assumed rates and unmeasured compartment fractions.

## What ran together

A normal merge joins HeLa `e0cedf0c5` and Boundless `f714613a2` over SC03 `4b6090449`. The [live coupling](../../../runs/hela/unified.py) projects supported families into one state advanced by [Cell](../../../runs/hela/cell.py). Each derivative uses the current substrates and available chains. The stock table is an observation. It cannot initialize the full catalogue.

The [default pulse](pulse/scenario.json) began with 250,000 cells in 2 mL, 10 nM free queuine, 312.5 nM diferric transferrin and 10 ng/mL EGF. In 62.2 seconds the integrator advanced 63,079 states through 16 hours with 10,287 derivative calls, 28 Jacobians and 127 factorizations. The [trajectory](pulse/trajectory.csv.gz) contains 17 samples. [Shared amounts](pulse/stocks.csv) and the [endpoint cohorts](pulse/cohorts.csv.gz) expose the same solution.

- All 6,036 distinct named protein accessions had positive chain completion and intrinsic loss rates at 16 h. Together they held 156.51 pg per cell. The other protein mass stays in aggregate cohorts. Naming a protein establishes its expression cost without implying that all its reactions are present.
- 1,203 named cohorts had explicit delivery or assembly routes, including 904 with populated immature states. All 166 homomer routes had positive particle amounts. All 89 soluble Complex Portal pairs and 68 other contacts had nonzero occupancy. Weak modeled encounters can be far below one copy per average cell.
- Nuclear RNA used 952 donor profiles, 4,538 RefSeq and 478 GENCODE matches, and 71 effective length profiles including aggregate messages. The fed capacity calculation applied a 1.60-fold effective speed adjustment. QTRT retains direct release by default and its selectable processing route.
- The receptor internalized 23.191 pmol of Fe. Acid release, NADPH-dependent STEAP3 and DMT1 passed 23.156 pmol into the labile pool. Labile Fe rose from 0.50 to 2.53 µM cytosol-equivalent and ferritin accumulated 58.89 µM Fe. Background iron also enters this pool. The no-added-ligand arm delivered less than 0.000001 pmol from transferrin.
- Across default samples the maximum absolute glucose-carbon residual was 0.00130 pmol or less against 1.44 million pmol net glucose uptake. Ligand imbalance stayed below 0.000000017 pmol. These checks cover the declared balances. Buffered phosphate, proton activity, some amino-acid supplies, cofactor loading and other external boundaries still preclude elemental closure of the whole cell.

## Matched comparisons

[Samples](pulse/comparison.csv) and [timings](pulse/runtime.csv) use the same inoculum, carbon conditions and queuine dose. The first four rows have no active added EGF or transferrin stimulus. The final row adds both, so their individual effects cannot be inferred from that contrast.

| Arm | Modified Asn at 4 h | Live cells at 16 h | Glucose uptake at 16 h, fmol/cell/h |
|---|---:|---:|---:|
| Earlier shared | 0.237301 | 341,639 | 314.51 |
| Earlier, delayed QTRT | 0.236861 | 341,639 | 314.51 |
| Expanded expression alone | 0.237331 | 341,650 | 314.51 |
| Combined chemistry | 0.174540 | 334,358 | 302.94 |
| Combined with both stimuli | 0.175072 | 332,139 | 302.46 |

The first two trajectory and stock CSV pairs matched the original checkpoint byte for byte. Splitting expression alone had little effect on these endpoints. In the separate [redox-only experiment](redox_recovery.csv), a 24 h interruption of new loading delayed half-recovery of the shared shuttle after restart by 20.38 h for GOT1, 26.92 h for GOT2 and 24.41 h for MDH2. Direct half-activity reduced flux to about 69% for all three and washed out immediately. [Sampled rates](redox_interruption.csv) include competing GOT2 use, lactate, oxygen and redox.

```sh
./scripts/run-unified --allocation-only
./scripts/run-unified --holo-nm 0 --egf-ng-ml 0
uv run python -m runs.hela pulse --shared --cells 250000 --q-nm 10 --hours 16 --step 1 --stocks --output earlier
uv run python -m runs.hela pulse --shared --cells 250000 --q-nm 10 --hours 16 --step 1 --stocks --qtrt-delivery boundless --qtrt-rna processed --output delayed
```

The additional experiment scripts in this directory support longer comparisons, matched transferrin blanks, enzyme perturbations and the original 17-assay replay. Those full panels have **not** been completed on this final configuration. The K562 export and decay evidence and the MCF10A signaling comparison retain their source contexts. No MCF10A fit or K562 starting amounts were assigned to HeLa.

## Full source inventory

```sh
uv run python -m runs.shared_cell --short --steps 12 --inventory inventory
uv run python -m runs.shared_cell --sc01
```

The [catalogue run](inventory/donor_run.json) loaded all 11,207 enabled contribution files, assembled 57,663 components with 51,559 starting amounts and evaluated 74,826 flow or cycle rates over 12 intervals of 0.01 T. Of these, 23,084 received a positive grant in at least one interval and [14,274 amounts changed](inventory/donor_changes.csv.gz). There were no unresolved findings. The [alternative PRC2 run](inventory/resolved_prc2.json) also completed. The two underscore-prefixed contributions remain set aside under the project's loader convention.

[Module results](inventory/donor_modules.csv.gz) list 3,316 modules with a positive grant. [Inactive rates](inventory/donor_inactive.csv.gz) include 45,133 with a persistent empty reactant, 3,451 with a zero read and 3,158 without a persistent empty input. A zero read can be an inhibitor. Check the recorded input and its upstream supply before assigning an absence. The catalogue opts into independent proportional reservations, taking the minimum grant across stocks without reallocating unused capacity within a step. The default engine still requires joint rules.

This scenario uses illustrative U and T. It does not put every rate on the physical HeLa clock. The [projection table](../../../runs/hela/promoted.tsv) records candidates, source IDs, blocked identities and dedicated owners. [Complex](../../../runs/hela/complex_rosters.tsv) and [partner](../../../runs/hela/partner_rosters.tsv) tables preserve alternatives. Unmatched accessions need specific abundance or RNA evidence. Multi-step assemblies need a physical partner and cargo balance. Unmapped rates need compartment-specific substrates and a time scale. The model remains independent of the separate covert-human-cell project and Human-GEM checkout.

## Supply interface

The expression program owns translation, bulk allocation, chain completion and retirement. Delivery and binding hold subsets. The energy state owns all cytosolic and matrix adenylates. Cytosolic charging spends ATP to AMP and elongation spends two GTP per residue with explicit GDP recharge. Both replace earlier proxies. Pump, folding and other resolved costs replace fixed shares of background use. Mitochondrial translation retains its effective convention. Charging and tRNA queuine modification are distinct.

Use positive uptake into the cell. Most coupled fluxes are fmol per live cell per hour. Fuel and core energy rates are per second. Multiply fmol/cell/h by live cells and divide by 1,000 for pmol/well/h. One HeLa U is 0.94 amol at the reference cytosol volume. Use the actual compartment water for concentrations. Reuse the finite bath, signed exchange and loss ledgers when replacing an effective supply. Preserve accumulated stocks through feeding with `Trace.continue_with`.
