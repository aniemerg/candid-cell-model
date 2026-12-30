# A model of the human cell

An open attempt to put a whole human cell into one runnable model.

## Run the combined HeLa cell

After `uv sync`, run the following command from this checkout.

```sh
./scripts/run-unified
```

The [combined cell](calibration/hela/unified/README.md) ran a 16-hour pulse with 6,036 named proteins on one clock. The command prints a new output directory containing the trajectory, shared stocks, protein cohorts and scenario. The separate [full catalogue run](calibration/hela/unified/inventory/donor_run.json) exercised all 11,207 enabled contribution files in illustrative units.

## Human-GEM nutrient supply

The [Human-GEM study](calibration/hela/human_gem/README.md) includes the full metabolic network, the feeding and withdrawal experiments, and saved results. Its [resource adapter](runs/hela_gem/README.md) uses the shared HeLa cell. Run it from the repository root with `PYTHONPATH=src:. python -B -m runs.hela_gem --output /tmp/hela-gem-example` in the study environment.

The unified pulse and the Human-GEM study are separate configurations. The saved trajectories come from their respective pre-merge runs.

## Earlier project coverage

<!-- progress -->
![7,063 of 20,414 human proteins have a place in the model](docs/progress.svg)

**9,550** contribution files · **33,060** tracked amounts
<!-- /progress -->

The bar counts the human proteins that have an amount of their own in the model. It measures coverage, not accuracy, and a finished cell would need far more than a full bar. [How it is counted](docs/cell.md#the-progress-count).

## Run the HeLa experiments

This branch includes a [reduced HeLa model](runs/hela/README.md), [calibration results](calibration/hela/README.md) and an [offline scorecard](calibration/hela/scorecard/index.html). Open the local HTML file to compare measured and simulated values, inspect residuals or export individual series. The experiments use selected SC03 stocks in physical time. The catalogue figures below describe the wider project.

## What is in the model

Each contribution describes one mechanism: an enzyme acting on its substrate, a complex forming, a cargo moving between compartments, a gene being switched on. All of them draw on one shared inventory. When one mechanism uses up ATP, a receptor or a free binding partner, less is left for the others.

The contributions cover metabolism, transcription and RNA processing, translation, protein folding and turnover, membrane traffic, the cytoskeleton, chromatin and signaling. For example, [this file](runs/contributions/l05_yae1.py) follows the YAE1–LTO1 adapter as it brings the ribosome-splitting protein ABCE1 to the machinery that installs its iron-sulfur clusters.

## Where it stands

The project is **accumulating biology**. The earlier coverage graphic counts declared proteins. The [current inventory](calibration/hela/unified/README.md) distinguishes assembly, rate evaluation and activity.

- **Both scenarios run.** The full catalogue advances in illustrative units. The HeLa model integrates the compatible, physically mapped mechanisms in hours.
- **Many rates are assumed.** HeLa trajectories are conditional simulations. Several observations remain unexplained.
- **Most contributions were written by AI agents** using public databases and papers. Execution alone does not establish biological accuracy.

Nothing here should be used for medical decisions.

## Try it

You need [uv](https://docs.astral.sh/uv/) and Python 3.12 or later.

```bash
uv sync
```

Run a small example in which two versions of the PRC2 complex compete for the same partners:

```bash
uv run python -m runs.shared_cell --sc01
```

Find every file that mentions a protein:

```bash
grep -rli "glb1" runs/contributions
```

## The engine

The contributions are written in `cellmodel`, a Python notation and simulation engine that lives in this repository. It refuses to guess. When a question has no determined answer, such as two processes competing for the same molecule with no rule for sharing it, the engine says what is missing instead of returning a number. [The engine guide](docs/engine.md) covers the notation, the kinds of answer and the tests.

## Where to go next

| Page | What it covers |
| --- | --- |
| [A guide to the cell](docs/cell.md) | How the model is organised, how to find a protein, what the numbers mean |
| [Working on the model](AGENTS.md) | How to add a mechanism, for people and AI agents |
| [Sources](docs/sources.md) | The databases and datasets behind it, and their terms |
| [The engine](docs/engine.md) | The notation, the simulator and its limits |
| [Computed results](RESULTS.md), [design decisions](CALLS.md) | The engine checked against worked examples, and the choices made in building it |

No license has been chosen yet.
