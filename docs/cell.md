# A guide to the cell

[Back to the README](../README.md)

[Follow a protein from its message to a shared reaction](protein-supply.md)

## How it is organised

The model is one cell with a shared inventory. A **stock** is an amount of something in one compartment, such as `lysosome.active_glb1`. A **component** is a rule that reads some stocks and changes others. Two mechanisms affect each other when they use the same stock.

| Where | What it holds |
| --- | --- |
| [`runs/contributions`](../runs/contributions) | One file for each contributed mechanism. |
| [`runs/nuclear_inventory.py`](../runs/nuclear_inventory.py), [`runs/expression_inventory.py`](../runs/expression_inventory.py) | The cell, its compartments and the first shared stocks. |
| [`runs/protein_turnover.py`](../runs/protein_turnover.py) | Synthesis and degradation for a protein with no fuller account of either. |
| [`runs/shared_cell.py`](../runs/shared_cell.py) | Puts every contribution into one cell. |

File names start with a tag such as `l07_`. It records which line of work a file came from and has no biological meaning.

## Finding a protein

Search the stocks and the text by gene symbol:

```bash
grep -rli "glb1" runs/contributions
```

Each file opens with a description of the mechanism, its evidence and what was left out. The `source` text on a component explains that component's rates.

## Units, and what the numbers mean

Amounts are in **U** and times in **T**. Both are arbitrary: no file fixes how many molecules make a U or how many minutes make a T. Values are of three kinds, and each file should say which it uses.

- **Measured:** taken from a cited experiment, with its units and context.
- **Borrowed:** taken from a related protein, species or system.
- **Assumed:** chosen so that the mechanism can be written down. Most rates are of this kind.

An assumed rate can show which way an effect goes. It cannot say how large the effect is in a real cell.

## Small examples that run

These are complete on their own. They use the same components as the full cell.

`uv run python -m runs.ezh1` follows EZH1 assembling into PRC2, which then methylates histone H3 at lysine 27 ([UniProt Q92800](https://www.uniprot.org/uniprotkb/Q92800/entry), [Shen et al.](https://pmc.ncbi.nlm.nih.gov/articles/PMC2630502/)). Three controls remove the enzyme, its partners or its activity. The [example](../runs/ezh1.py) uses invented rates.

`uv run python -m runs.shared_cell --sc01` has two versions of PRC2 compete for the same partners and the same sites ([CPX-2320](https://www.ebi.ac.uk/complexportal/complex/CPX-2320), [CPX-2329](https://www.ebi.ac.uk/complexportal/complex/CPX-2329)). Adding the second one changes how much of the first assembles.

## The whole cell

The [saved catalogue run](../calibration/hela/unified/inventory/donor_run.json) advanced 11,207 contribution files for 0.12 T in illustrative units. The [unified HeLa run](../calibration/hela/unified/README.md) and the [Human-GEM supply study](../calibration/hela/human_gem/README.md) use physical time in separate configurations.

## The progress count

### Human proteins represented

The denominator is the [20,414 reviewed human entries in UniProtKB 2026_04](../data/human_proteins.tsv), roughly one per protein-coding gene. Isoforms and modifications do not increase this count. We take the union of two sets of accessions.

- A contribution counts a protein when a stock is named for its gene and the file also mentions the capitalized gene symbol or accession. This heuristic can miss aliases or mistake a reused symbol for a protein. The tracked amount count is the number of distinct starting stock keys in these files.
- [Human-GEM mappings](../calibration/hela/human_gem/genome_data/genes/README.md) associate 1,952 genes with HeLa protein amounts, including one symbol-based proxy. Many amounts change with a shared protein group. The other 907 genes share an assumed budget and add no accessions through this mapping.

The merged checkpoint has 8,117 contribution accessions and 1,952 mapped accessions, with 1,512 in both sets. That gives 8,557 distinct proteins. Representation alone says little about activity or predictive accuracy.

### Metabolic network size

The blue bar counts [Human-GEM v2.2.0 reaction IDs](../calibration/hela/human_gem/results/matched/full_reactions.csv) once each, including transport and exchange. The pale band spans the rounded sizes of two published human reconstructions. [Human1](https://pmc.ncbi.nlm.nih.gov/articles/PMC7331181/) reported 13,417 reaction entries. [EHMN 2026](https://www.mdpi.com/2218-1989/16/4/236) reported 22,642. Compartment-specific steps, lipid variants and exchange conventions affect those totals.

The band gives an order of magnitude for a human metabolic network. Its endpoints are examples, so we cannot infer the percentage of all human chemistry captured or the number of reactions missing in HeLa.

### Activity in the saved simulations

The denominator is all 12,677 Human-GEM reaction IDs in the [matched study](../calibration/hela/human_gem/results/matched/full_coverage.json). An ID counts once if total gross throughput exceeded 0.000001 pmol in at least one 24-hour arm with leucine supplied, withdrawn or restored. The union contains 662 IDs. A zero can reflect the medium, a model constraint or an alternative route. This percentage describes simulation activity under those conditions.

### Shared HeLa goals

The [five commitments](hela-goals.md) use the named genes in the saved HeLa run and a set of specific cellular responses. The protein inventory above has a wider scope. Refresh the HeLa bars independently with `python3 scripts/hela_progress.py --write`.

### Refresh the inventory graphic

The generator reads the contribution files, mapped stocks and saved activity summary. It does not rerun the experiments.

```bash
uv run python scripts/protein_progress.py --write
```
