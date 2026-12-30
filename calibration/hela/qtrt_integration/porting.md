# Bringing a Boundless mechanism into HeLa

Use this as a worked example while refactoring. Each step has a local artifact that can survive changes to the runner.

1. **Pin the two parents and run the unchanged cell.** Save the exact command, input units, observables and score masks in fresh directories. Here the [parameters](results/parameters.json) and [protocol](protocol.md) identify a 250,000-cell pulse. The original output had 430 trajectory columns and 94 stock columns. Every original value matched the final default at all 17 sample times. Twelve additional trajectory columns describe delivery and partitioning.
2. **Trace activation as well as declarations.** Resolve the donor selector, transcript, protein identity, units and unselected paths from pinned source text. The [inventory](source/source_inventory.json) shows that only GMPS had detailed supply enabled there. Retain the existing 403 and 415 residue calculations. Record QTRT2 release as equivalent and QTRT1 folding as an assumption.
3. **Give each quantity one owner.** Find the existing production flux after resource limits and the first consumer that needs a different amount. Here [expression](../../../runs/hela/expression.py) owns completed chains. [Delivery](../../../runs/hela/qtrt.py) partitions those totals for TGT. The optional [RNA path](../../../runs/hela/qtrt_rna.py) replaces two arrivals. Keep one partition function for initialization, rates, observations and [stock mapping](../../../runs/hela/stock_map.py).
4. **Compare matched starts and interventions.** Balance intermediate stocks under the common unperturbed preparation. Preserve the direct path, a transient-only start, affected and unaffected partners, loading and activity controls, and a neutral downstream response. Split [one living state](simulations.py) at restoration. A feed, a dose or an expression switch should alter only the intended inputs. Record raw deficits and conserved sums.
5. **Separate numerical, biological and measurement questions.** Reuse [observation times and masks](evidence.py) and an unrelated outcome. Measure each change alone before crossing them. Vary uncertain clocks, run lengths and solver resolution. Use [capacity limits](requirements.md) to check whether the proposed cause can explain the error. Freeze a new external contrast before reading its target values, and leave missing or unreliable records unscored.
6. **Make the adoption decision explicit.** Keep an equivalent source rule in its existing owner. Retain a plausible, distinguishable delay as an option when the rate is unmeasured. Preserve negative outcomes with the trajectory, assumptions and command. Here the RNA initialization changed once after the first runs revealed an unintended change in initial supply. Both starts remain reproducible.

## Separation points for a refactor

| Layer | Current location | Contract to preserve |
|---|---|---|
| Donor records | [Source extraction](source_map.py) | Pinned Git blobs, no donor execution |
| Cell | [Shared state and rates](../../../runs/hela/cell.py) | Direct default, optional states, live continuation |
| Experiments | [Runner](__main__.py) and [scenarios](experiments.py) | Fresh directory, named sections, parameter snapshot |
| Comparison | [Readouts](summarize.py), [plots](plot.py) and [evidence](evidence.py) | Same sample times, arms, masks and units |
| Future work | [Decision](README.md) and [source limits](sources.md) | Explain what would change the decision |
