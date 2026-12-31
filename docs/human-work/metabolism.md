# Human metabolism and transport

The [12,677 reactions](metabolism.tsv) cover the complete pinned human reconstruction. Follow each reaction ID into [53,961 signed coefficients](metabolism-stoichiometry.tsv), then trace the [8,349 compartment-specific metabolites](metabolites.tsv) and [2,859 gene identifiers](metabolism-genes.tsv). A negative coefficient consumes a molecule in the written direction, a positive one produces it. Reversal flips both signs. A molecule in two compartments needs distinct amounts and a transport process.

```sh
python3 scripts/human_work.py metabolism reaction=MAR00001
python3 scripts/human_work.py metabolism-stoichiometry reaction=MAR00001
python3 scripts/human_work.py metabolites metabolite=MAM00001c
```

Check the gene rule for alternative catalysts and required subunits. Reuse protein supply, active forms, local substrate and product stocks. A reversible flag gives no information about net flux in a specific cell. Separate exchange, biomass and bookkeeping columns from enzyme chemistry. Search the [existing metabolic model](../../calibration/hela/human_gem/genome_data/) for current owners. A reaction may already be present even if the HeLa scenario carried zero flux.

These tables reformat [Human-GEM v2.2.0](https://github.com/SysBioChalmers/Human-GEM/tree/142eb12c093b8c713967de3b3699e7a6d9196f13), SysBioChalmers, [CC BY 4.0](../../calibration/hela/human_gem/genome_data/LICENSE.md). They include the original reaction identifiers, gene rules, stoichiometry and available literature references. The [builder](../../scripts/human_metabolism.py) reads the pinned MAT file as data.

```sh
uv run --no-project --with scipy python scripts/human_metabolism.py calibration/hela/human_gem/genome_data/Human-GEM.mat
```
