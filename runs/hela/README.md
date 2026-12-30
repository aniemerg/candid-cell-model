# A runnable HeLa cell in a culture well

For the largest combination, run `./scripts/run-unified` from the repository root. See the [combined run and limitations](../../calibration/hela/unified/README.md). The commands below reproduce the earlier reference experiments.

Use `--shared` to run the same parameter set used in the [cross-study comparison](../../calibration/hela/README.md). The model follows a representative living cell and its changing population. It connects tRNA modification, expression, enzyme assembly, carbon and energy use, growth and cell loss. The shared configuration has 223 state variables, with 36 named gene products and five background cohorts. Some variables are cumulative fluxes or diagnostic amounts.

This is a reduced projection of SC03 at `4b6090449`. It runs independently of full catalogue assembly. The earlier SC03 checkout, SC01 regression scenario and author queue remain separate. It uses public HeLa data and is independent of the neighboring covert-human-cell project.

## Run it

Work from the root of this checkout. Python 3.12+ and the repository's `stiff` dependency group supply NumPy and SciPy. The local commands below use the existing sibling environment. On another checkout, set `py` to an interpreter with those packages.

```sh
export PYTHONPATH=src:.
py=../sc03/.venv/bin/python
out=$(mktemp -d)

"$py" -B -m runs.hela pulse --shared --cells 250000 --q-nm 10 \
  --hours 16 --stocks --output "$out/pulse"

"$py" -B -m runs.hela culture --shared --q-nm 0 --glucose-mm 5 \
  --glutamine-mm 2 --cells 50000 --volume-ml 1.6666666666666667 \
  --feed-every-h 16 --hours 72 --output "$out/fed"

"$py" -B -m runs.hela salvage --shared --genotype QNG1_KO \
  --Q-nm 250 --hours 24 --output "$out/salvage"

"$py" -B -m runs.hela --list-targets
"$py" -B -m runs.hela --help
echo "$out"
```

Each directory contains `trajectory.csv` in physical units and `scenario.json` with the actual parameters, interval boundaries and external inputs. `--stocks` adds `stocks.csv` with the exact SC03 stock keys for the mapped subset. Use a new directory to preserve a run. `--step` sets the observation spacing in hours. The implicit solver chooses its own steps.

For the separate 24 h calibration, add `--q-conversion hung` to the salvage example. To repeat the combined transport and salvage hypothesis, add `--q-conversion hung --q-surface base_fast`. The latter changes only SLC35F2 turnover for free q while preserving the Q capacity. See [the crossed comparison](../../calibration/hela/outputs/q_specific/overview.csv).

The first two examples give the common-cell Zhang pulse and 5 mM Singh feeding conditions. The third is a new application of the shared candidate to nucleoside salvage. See the [original frozen forecast](../../calibration/hela/frozen/nucleoside/hung.csv) for the separate quantitative QNG1 challenge. Without `--shared` the CLI keeps earlier, smaller reference scenarios available. A preparation alone changes the q/Q assumptions and default cell count. It does not enable the rest of the shared model.

## Optional QTRT timing

Both subunits are assembly-ready at chain completion by default. To run the [Boundless comparison](../../calibration/hela/qtrt_integration/README.md), add `--qtrt-delivery boundless` to the shared pulse. This delays QTRT1 with a configurable first-order folding rate (`--qtrt-folding-h 6`, per hour). QTRT2 still arrives directly. Use `--qtrt-start empty` to start with all existing chains mature.

Independently, `--qtrt-rna span` or `--qtrt-rna processed` replaces the two direct message arrivals. The latter includes processing and export. The defaults are 1.5 kb/min and 6/h for each non-elongation step. These are timing hypotheses. The [source map](../../calibration/hela/qtrt_integration/sources.md) describes the assumptions.

## Which quantities interact?

- **One finite well.** Free queuine (q) and queuosine (Q) compete for surface SLC35F2. A separate estimated residual route admits q. The KO retains that route. An effective kinase consumes ATP to form Q-5′MP. QNG1 then releases q and ribose 5-phosphate. Free q bypasses QNG1. Compare [Burtnyak et al. Fig. 4](https://doi.org/10.1073/pnas.2425364122) and [Hung et al. Figs. 2 and 4](https://doi.org/10.1093/nar/gkac1231). The kinase identity and its absolute activity in these cells are unknown.
- **One active TGT pool.** QTRT1 and QTRT2 assemble into an active heterodimer. His, Asn, Asp and Tyr tRNAs compete for that pool. Each exchange consumes one q and releases one guanine. Asp and Tyr may then acquire sugar. Their total modified amounts already contain their glycosylated forms. The former His + Asn stocks are aggregate readouts. [Stock mapping](stock_map.py) and [native SC03 components](native.py) show which quantities are shared.
- **One expression budget.** [Protein production](expression.py) consumes mRNA template capacity, free ribosomes and energy. Named chains are removed from the bulk budget. Active complexes, surface fractions and free subunits share those chains. Synthesis, intrinsic loss and growth dilution are distinct. Changing catalytic activity leaves the chain inventory in place. Altering loading lets committed ribosomes finish. Relative codon residence effects are conditional estimates. A change in reporter output does not establish a change in protein production in a cell.
- **Metabolic response.** [Glycolysis](metabolism.py), [lower glycolytic intermediates](lower.py), glycogen storage, lactate exchange, [glutamine metabolism](fuel.py), matrix and cytosolic ATP and translation draw on the same inventory. Active enzyme and substrate availability limit rates. [Adaptation](adaptation.py) and [glucose support](glucose_transport.py) constrain biosynthetic demand. [PI-based loss](survival.py) separates growth of living cells, removal and retention of stained events. Only living cells use nutrients. PI staining, viable counts, segmented objects and dry mass have different measurement models.
- **External conditions.** Glucose and organic acids are buffered unless `--batch` is supplied. The shared cell also has finite glutamine in batch. Oxygen is buffered. `--feed-every-h` renews glucose, lactate, pyruvate and glutamine, retaining q/Q. `--dose-every-h` adds q/Q without renewing carbon. Samples at an intervention give the pre-intervention state. `--hypoxia full` supplies a sustained nominal 1% O₂ condition and a transcriptional response inferred from [GSE186370](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE186370). Setting only `--oxygen-mm` changes the bath. Neither identifies a continuous oxygen-response curve.

## What is measured, estimated or assumed?

[shared.configure](shared.py) fixes one parameter set without an assay-name input. Boundary conditions, genotypes, doses and measured starting fractions can vary. `--shared` with explicit overrides is useful for sensitivity experiments. It should be recorded separately from the unchanged cross-study candidate.

| Quantity | Value or choice | Basis and limitation |
|---|---|---|
| Reference amount | 1 U = 0.94 amol per cell, equivalent to 1 µM in 0.94 pL | [Context](context.py) uses a separate cytoplasm measurement. The 2.425 pL whole-cell volume applies to different readouts. |
| Well | 2 mL and about 543,243 starting cells unless overridden | The volume follows the q/Q studies. The count is a fitted scenario. The 250,000 pulse inoculum is also assumed. 1 nM in 1 mL is 1 pmol. |
| Protein | 250 pg per reference cell | [Development proteomes](../../calibration/hela/data/abundance/) provide abundance scales. Total chain abundance can greatly exceed accessible or active enzyme. |
| Expression | 6 residues/s before codon and energy effects, focused template estimates | [Template estimates](../../calibration/hela/outputs/template_estimate/) and [ribosome allocation](../../calibration/hela/outputs/allocation/) constrain relative workloads. Absolute active fraction, speed and untranslated pools are uncertain. |
| Growth | 24.67 h turnover reference, 0.022751205/h net fed count slope | [Turnover](turnover.py) uses a growth reference. The second number comes from [untreated HeLa image counts](https://doi.org/10.1038/s42003-026-10272-2). Add back basal loss once for a gross production request. Half the request is glucose-sensitive by assumption. |
| tRNA | 3.5 U for the four acceptor families together in the common preparation | [Composition alternatives](../../calibration/hela/data/trna_abundance/) disagree. The scale, use of whole-family estimates and mature tRNA lifetime are conditional. [Fitted preferences](trna.json) use the two-dose experiment. |
| q exit | 0.9/h returned to the medium | Effective rate from [delivery scenarios](preparations.py). `--q-surface traffic` and `--q-unrecovered-fraction 0.5` are separate sensitivity options. The latter redirects half the same first-order exit to a counted but unobserved reservoir. No molecular destination was identified. |

## Continue a living culture in Python

```python
from runs.hela.cell import Cell, CellConfig, Condition
from runs.hela.salvage import Exposure
from runs.hela.shared import configure

boundary = CellConfig(
    well=Exposure(base_nm=0, initial_cells=50_000, medium_ml=10 / 6),
    finite_glucose=True,
    finite_organic_acids=True,
)
cell = Cell(configure(boundary))
first = cell.integrate([0, 8, 16], Condition(glucose_mM=5, glutamine_mM=2))
second = first.continue_with([24, 32], renew_carbon=True)
for row in first.rows() + second.rows():
    print(row["time_h"], row["cells"], row["glucose_mM"], row["energy_charge"])
```

The model retains protein, tRNA, stress and intracellular metabolites through a renewal. [cell.py](cell.py) gives the state blocks and the balance equations. Intracellular carbon and adenylates use fmol per living cell, cumulative well amounts use pmol, gene-specific expression states are scaled to explicit reference inventories, and time is in hours. The balance columns check named transfers. Missing amino acids, unrepresented maintenance, donor replenishment and other external supplies keep this an open system. A small numerical residual cannot establish biological closure. The population is continuous and averaged. The separate single-cell mass and volume experiments do not create a cell-cycle distribution inside this integrator.
