# A model of the human cell

[Find a human mechanism to contribute](docs/human-work/). The inventory spans cell types, tissues and states. HeLa is one application.

An open attempt to put a whole human cell into one runnable model.

<!-- progress -->
![Protein coverage 8,557 of 20,414 (41.9%). Human-GEM contains 12,677 reactions. Other human networks span roughly 13,000–23,000 entries. The HeLa simulations used 662 of 12,677 (5.2%).](docs/progress.svg)

**11,207** contribution files · **51,528** tracked amounts · **440** additional proteins from Human-GEM
<!-- /progress -->

Protein coverage counts each reviewed UniProt accession once. The blue band shows the approximate size of published human metabolic networks, from [Human1](https://pmc.ncbi.nlm.nih.gov/articles/PMC7331181/) to [EHMN 2026](https://www.mdpi.com/2218-1989/16/4/236). Their counting rules differ, so the total number of distinct reactions in humans remains uncertain.

Activity measures the share of Human-GEM reactions used in at least one [24-hour HeLa simulation](calibration/hela/human_gem/README.md#network-coverage). It depends on the conditions. [How the three measures are calculated](docs/cell.md#the-progress-count)

## Five goals for the shared HeLa model

[Pick up work on a gene, regulatory link, signal, cycle step or repair process](docs/hela-work/README.md).

![Genome and chromatin · 0 of 6,036 genes (0%). Transcriptional regulation · 6 of 6,036 genes (0.1%). Signal transduction · 5 of 15 routes (33.3%). Cell-cycle control · 0 of 6 steps (0%). Nuclear maintenance · 0 of 6 repair processes (0%).](docs/hela-progress.svg)

The first two bars count genes whose transcription responds to local chromatin state or a specific regulator in the 16-hour HeLa run. The remaining bars track [the routes, steps and repair processes we aim to model](docs/hela-goals.md). A mechanism counts when it runs and another process uses its result.

## Run the combined HeLa cell

After `uv sync`, run the following command from this checkout.

```sh
./scripts/run-unified
```

The [combined cell](calibration/hela/unified/README.md) ran a 16-hour pulse with 6,036 named proteins on one clock. The command prints a new output directory containing the trajectory, shared stocks, protein cohorts and scenario. The separate [full catalogue run](calibration/hela/unified/inventory/donor_run.json) exercised all 11,207 enabled contribution files in illustrative units.

## Human-GEM nutrient supply

The [Human-GEM study](calibration/hela/human_gem/README.md) includes the full metabolic network, the feeding and withdrawal experiments, and saved results. Its [resource adapter](runs/hela_gem/README.md) uses the shared HeLa cell. Run it from the repository root with `PYTHONPATH=src:. python -B -m runs.hela_gem --output /tmp/hela-gem-example` in the study environment.

The unified pulse and the Human-GEM study are separate configurations. The saved trajectories come from their respective pre-merge runs.

## Run the HeLa experiments

This branch includes a [reduced HeLa model](runs/hela/README.md), [calibration results](calibration/hela/README.md) and an [offline scorecard](calibration/hela/scorecard/index.html). Open the local HTML file to compare measured and simulated values, inspect residuals or export individual series. The experiments use selected SC03 stocks in physical time. The catalogue figures above describe the wider project.

## What is in the model

Each contribution describes one mechanism: an enzyme acting on its substrate, a complex forming, a cargo moving between compartments, a gene being switched on. All of them draw on one shared inventory. When one mechanism uses up ATP, a receptor or a free binding partner, less is left for the others.

The contributions cover metabolism, transcription and RNA processing, translation, protein folding and turnover, membrane traffic, the cytoskeleton, chromatin and signaling. For example, [this file](runs/contributions/l05_yae1.py) follows the YAE1–LTO1 adapter as it brings the ribosome-splitting protein ABCE1 to the machinery that installs its iron-sulfur clusters.

## Where it stands

The project is **accumulating biology**. The [current inventory](calibration/hela/unified/README.md) distinguishes assembly, rate evaluation and activity.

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
