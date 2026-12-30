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

`uv run python -m runs.shared_cell` assembles every contribution and runs the result. **It does not work at present**, because some proteins are defined by more than one file. An earlier state of the model did assemble, and completed one step of 0.01 T with some rates undefined. The whole cell has never been run for longer than that. While the project is accumulating biology, this is [expected](../AGENTS.md).

## The progress count

A protein counts when a stock is named for its gene and the same file gives the gene symbol in capitals or the UniProt accession. The total is the reviewed human proteins in UniProtKB, about one for each protein-coding gene. Recompute it with:

```bash
uv run python scripts/protein_progress.py --write
```

It measures coverage only. A protein counts the same whether its file has a detailed mechanism or a single assumed rate. The count misses proteins held under the name of a complex, a family or an alias. It can also include a protein whose symbol means something else in that file. It leaves out modified forms, isoforms, RNA, lipids and metabolites, although the model holds many of these.
