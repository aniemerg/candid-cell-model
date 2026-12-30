# Integrating the HeLa supply calculation

See [the runnable study and data](../../calibration/hela/human_gem/README.md) for commands, a trajectory and measured comparisons. This directory contains an opt-in calculation against the HeLa QTRT checkpoint `e0cedf0c5236553f9ce45d97475d952a3b659e9e`. Keep the implementation separate from the consolidation branch until the integrator maps the shared resources below.

## Two interfaces

The default couples **all 12,677 original Human-GEM v2.2.0 reactions** to the living host. [Genome](genome.py) and [Sites](genome_source.py) keep the complete 8,349-row stoichiometry, bounds, gene rules and identifiers. Their sparse problem expands directions and alternative catalysts. [The kinetic routes](routes.py) represent 223 source reactions with fast dynamics or special ownership. [The host records](host_flux.py) relate another 38 source IDs to existing metabolism and bath exchanges. Those IDs remain in the full matrix. The [source notes](../../calibration/hela/human_gem/genome_data/README.md) distinguish release data, constrained choices and locally supplied interfaces.

**Run the living population** with `python -B -m runs.hela_gem --output /tmp/hela-example` from the repository root with `PYTHONPATH=src:.`. [Culture](culture.py) carries the accepted state, medium references and exposure condition. [Adapter](adapter.py) appends the new inventories and extensive tallies to the existing cell. It is the only owner of the new packed layout and the host rate conversions. The shared host remains available with no coupling when `Inputs.resources` is absent.

**Recompute four decisions from named quantities** using the [saved mapping](../../calibration/hela/human_gem/results/matched/mapping.json) and [inputs](../../calibration/hela/human_gem/results/matched/boundary.json). The replay entry point imports no `runs.hela` code. It does not read measured outcomes or use saved trajectories to generate rates.

```sh
export PYTHONPATH=src:. PYTHONDONTWRITEBYTECODE=1
py=../sc03/.venv/bin/python
out=$(mktemp -d)
ref=calibration/hela/human_gem/results/matched
"$py" -B -m runs.hela_gem.replay "$ref" --output "$out"
diff -u "$ref/port.csv" "$out/port.csv"
diff -u "$ref/budgets.csv" "$out/budgets.csv"
```

A platform or LP solver change can select different points on a degenerate face. Check totals, signs, capacities and conditional ranges before attributing a path difference to a biological change. These fixtures describe actual accepted switch times. `fed` and `withdrawn` are two baths applied to the same 8 h cell. `depleted` and `refed` are two baths applied to the same 16 h depleted cell. [port.csv](../../calibration/hela/human_gem/results/matched/port.csv) gives a compact comparison. [budgets.csv](../../calibration/hela/human_gem/results/matched/budgets.csv) distinguishes gross turnovers from the effective costs used against the remaining capacities. A requested limit can fall slack after another resource is cut. A fully used enzyme can be serving a secondary process while translation stays at full rate.

```python
import json
from pathlib import Path
from runs.hela_gem.port import open_solver, request, decide

saved = Path("calibration/hela/human_gem/results/matched")
solver = open_solver(json.loads((saved / "mapping.json").read_text()))
example = json.loads((saved / "boundary.json").read_text())["refed"]
decision = decide(solver, example["inputs"])
print(decision["output"]["actual_aa_s"])

# In the integrating host, hold only the route selection across a window.
initial = request(solver, example["inputs"])
plan = solver.plan(initial)
result = solver.allocate(initial, plan)
# At every rate evaluation use solver.allocate(current_boundary, plan).
```

For the later port, generate `Boundary` from the new host on every rate call. [port.py](port.py) validates the keyed arrays and translates them into [material.py](material.py) quantities. Regenerate `active`, `capacity`, `snat2`, `request`, all stocks, fuel rates and medium from the new host. Treat reference copies in the mapping as provenance. Catalyst capacities are current fmol/viable cell/h before the additional scenario factors, substrate competition and host reservations. Follow [site_owners.csv](../../calibration/hela/human_gem/results/site_owners.csv) by accession. The [cohort table](../../calibration/hela/human_gem/results/cohorts.csv) gives the current grouping and separate synthesis and loss compositions. The old vector indices, absolute program length and packed restart are specific to this branch.

## Host seam

The only edits outside the new package and its calibration tree are local commits `50b033b22` and `ee607a16e`. The first adds an optional resource callback and growth ceiling. The second adds a named, optional turnover increment. Reapply their semantics where the combined host has changed.

| Existing operation | What survives and what changes |
| --- | --- |
| [Program.demand](../hela/expression.py#L399) and [Cell.rhs](../hela/cell.py#L555) | Keep live transcripts, engagement, Q-dependent elongation, crowding and mitochondrial requests. The new callback comes [after allocation of oxygen](../hela/cell.py#L653), before any derivative. |
| [Model.offer](../hela/fuel.py#L201) | Keep Gln/Glu and ATP responses, actual SNAT transport, GLS, GOT/GLUD and adenylate control. Ignore the offered protein Q/E shares and 0.05 amide estimate. Use realized residue-specific incorporation minus recovered material for both. Replace one quarter of nonspecific Glu loss with explicit routes. |
| [Window.allocate](adapter.py) → [fuel.derivative](../hela/fuel.py#L260) | The host advances the sole Q/E stocks. Add signed LAT and ASCT2 exchange once to net medium Gln. Amide donation minus GLUL is one signed Q→E transfer. Assign remaining nonprotein Glu uses and cystine exchange to `glutamate_loss`. Host ammonium records gross production. Only the part left after GLUL enters the medium. |
| [Program.flux](../hela/expression.py#L407) | Apply the returned translation fraction once through the existing availability factor. Apply `transcription` to newly recruited messages. Clamp gross growth to live protein gain and paid RNA, DNA and membrane supply [before dilution](../hela/expression.py#L438). Unsplit protein stays in the living mean cell. Mortality remains a separate host term. |
| [Metabolic rates and derivative](../hela/metabolism.py#L562) | Keep the existing glucose, organic-acid, oxidative ATP and O₂ equations. Explicit G6P, DHAP, 3PG and pyruvate demands replace the corresponding portion of pyruvate biosynthesis first. Debit G6P, half a six-carbon unit per DHAP, 3PG and signed cytosolic NADH in `Adapter.rhs`. Direct pyruvate use stays in the host derivative. |
| [Respiration](../hela/metabolism.py#L410) | Reserve host sites first. Reassign 0.5 O₂ per DHODH quinol or additional matrix NADH from pyruvate oxidation at 2.5 O₂/pyruvate. Keep the host ATP yield on those pairs. Matrix NADH diverted from the host shuttle gives up its 0.5 O₂ and associated ATP. Direct oxidative reactions in the full allocation displace pyruvate oxidation and lose the corresponding respiratory ATP. They consume the displaced O₂. |
| [Energy and protein updates](../hela/cell.py#L727) | Retain four high-energy phosphate equivalents per actual residue including one ATP→AMP. Charging columns have zero extra adenylate debit. NME cycles two GTP per residue at that existing cost. Unassigned cytosolic and matrix ATP retain 90% and 97% of the original adapted demand. Replace the rest with realized path, activation and processing costs. |
| `Adapter.rhs` | For nontranslation ATP→AMP reactions and E1 activation, convert two equivalent ATP→ADP debits to one ATP→AMP by adding (+1, −2, +1) to cytosolic ATP, ADP and AMP per event. This preserves total adenine and energy. Host AK1 alone clears the resulting AMP. Reserve the absolute host AK flux before allocating further kinase use. |
| [Intrinsic turnover](../hela/expression.py#L427) and [clearance](clearance.py) | The host alone withdraws active protein. A share becomes inactive pending chains. Recycle only processed plus immediate residues. An impaired proteasome can accumulate inactive material. Neither growth nor death returns residues. Preserve that inventory at a medium change. |
| [Induced degradation](autophagy.py) | Add `bulk.retired` to the same host loss by cohort. Compute available residues from those chains once, outside basal proteasome routing. Reuse the same increment for nitrogen, mass, growth and the processing charge. Keep induction state across a feed. |
| [Albumin](genome.py) | Retained fluid uptake removes serum protein from the well into a lysosomal inventory. MAR05259 processing releases the modeled residues through lysosomal transport. Only processed albumin delivers amino acids. This external protein never enters the active host proteome. |
| [Feed history](culture.py) | Host offsets remain authoritative for glucose, glutamine, lactate and pyruvate. All other bath amounts follow signed path extents relative to the last exchange. A renewal changes extracellular references only. |

## Units and solution order

- Positive external flux means entry into the cell. Positive reaction flux follows the stored Human-GEM column. For signed rates `v` in fmol/viable cell/h, the well derivative is `v * N_live / 1000` pmol/h. One mM times one mL is 10⁶ pmol. There is no fixed-density conversion. Cytosolic and matrix stocks use fmol/cell, concentrations use mM and volumes use pL unless marked mL. `Q` in residue maps is glutamine. Queuosine stays in its own host state.
- [routes.py](routes.py) specifies signed human reaction IDs. [network.py](network.py) assembles `S @ paths` once. Repeated reactions have integer multiplicity. Bounds use the stated dry-mass conversion. Internal intermediates cancel, both directions of competing reactions spend a common catalytic budget, and the [endpoint table](../../calibration/hela/human_gem/results/path_endpoints.csv) lists net external and host transfers before incorporation. Hydrogen ions, water and salts can exchange with unresolved buffers.
- [Genome.solve](genome.py) selects full-network stoichiometries for the current proteome and N-glycan transfer, membrane lipids beyond PC and coenzyme replacement at expansion. It also accounts for serum protein delivery and lysosomal digestion. For each metabolic request try the requested flux, reduce to the largest feasible fraction if needed and minimize a positive throughput cost with penalties for scarce sites, uncertain enzymes and absent nutrients. Each resulting normalized reaction vector is a candidate for the interval. Isolated feasible fractions cannot be added to infer simultaneous production.
- [Supply.plan](supply.py) combines those candidates with the kinetic routes and **one joint budget** across shared enzyme rows, signed exchanges, stocks, energy and native reaction capacities. It fixes service in the order membrane repair, other RNA renewal, mRNA, serum uptake, serum digestion, protein synthesis, expansion, ASCT2 exchange. Expansion cannot subsidize earlier priorities. It then minimizes inventory shortfalls and routing costs. The alternative penalizes consumption of intracellular Gln. The plan nominates fractions of incoming amino-acid routes, never a future population or an imposed growth trajectory.
- At each derivative `Supply.allocate` recalculates saturation, competition, substrate use, release from finite stocks, restoration and energy. It reduces dependent requests together until actual fluxes can coexist. The frozen LP uses the planning horizon for reserves. Continuous allocation uses physiological access assumptions independent of that horizon. A newly replenished medium can restore uptake before intracellular leucine has recovered enough for charging. The finite-difference and rejected solver calls cannot modify a bath or a running total.
- A fixed-time range holds service and gross arrivals constant and optimizes the selected transport readout in each direction. [windows.csv](../../calibration/hela/human_gem/results/matched/windows.csv) reports ranges both for frozen planning and for actual instantaneous demands, which have different permissible stock draws. [Genome experiments](../../calibration/hela/human_gem/genome_experiments.py) separately explore near-minimal alternatives in the full allocation. These ranges are conditional on the model.
- Integrate the host and extra states together. For a different cell layout, build new rate and derivative translators. The original [observer](observe.py) and BDF sparsity map use the checkpoint layout. The [portable interface](port.py), signed projection, kinetics, supply solver and named requests do not require those offsets. Match `boundary.json` first, then the two feed branches, then the earlier coarse run with the callback absent.

## Accounting limits

The full reconstruction supplies specific requests. It has no additional biomass objective. Its internal balances, the kinetic projection, the host charge equation and the combined well exchanges have different boundaries. The sparse allocation is steady within each selected vector. Intracellular inventories, expression and cell numbers remain dynamic. A different joint choice of enzyme and pathway usage could permit more work than these fixed vectors. Reported residuals cannot establish whole-cell conservation across unresolved transfers.

In the [reaction table](../../calibration/hela/human_gem/results/matched/full_reactions.csv), net follows the release direction. Native exchanges are positive **out** of the modeled system. [Combined exchanges](../../calibration/hela/human_gem/results/matched/full_exchanges.csv) use the host convention, positive **into** the cell. The full-allocation column is included in total gross flow. The named instantaneous fixture gives the signed kinetic paths plus additional solver work. The full report adds passive host records after integration. The host computes respiratory ATP equivalents, so the ATP synthase extent is blank. A zero LP contribution says nothing about the size of the corresponding host process.

Growth here funds an average genome equivalent, RNA, membrane and coenzyme supply per gross birth. There is no cell-cycle clock, genome replication timing or proof of successful cytokinesis. See the [study limitations](../../calibration/hela/human_gem/README.md#what-remains-open) before interpreting an intervention.
