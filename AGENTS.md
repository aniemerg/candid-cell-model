# Working on the cell model

This applies to people and to AI agents.

**The project is in a biology accumulation phase.** The aim is to give more of the cell's proteins, reactions and processes a place in one shared model. Breadth of supported biology comes first.

- **Whether the whole cell assembles or runs does not block a merge to `main`.** It is fine for `main` to hold contributions that do not yet fit together.
- **Extending the model adds no tests.** Do not write tests for contributions, and do not ask for them in review. The tests in this repository belong to the engine in `src/cellmodel`. A change to the engine still needs them to pass.
- **Say what was done.** "Implemented" and "run" are different claims. Never describe a contribution as working or validated when it has not been run.

## Adding a mechanism

Each mechanism is one file in [`runs/contributions`](runs/contributions). It exports `parts`, its components, and `start`, the starting amount of each stock it declares. [The guide to the cell](docs/cell.md) shows how to find what is already there.

- **Search first.** Look for the gene symbol and its synonyms, and for the reaction. Reuse a stock that exists. If the mechanism is already present, deepen it or choose another.
- **Connect it.** A useful addition changes an amount that another component reads.
- **Cite it.** Put the source, its units and its context beside the code. Say which values are measured, which are borrowed from another protein or system, and which are assumed.
- **Name stocks for their genes**, such as `active_glb1`, and give the symbol in capitals or the UniProt accession in the text. The progress count relies on both.

## Habits that keep the pieces compatible

These are not merge gates. They are the faults that have cost the most time.

- One file owns each stock: its declaration, its starting amount and its sharing policy. Everyone else imports it.
- Avoid import loops. If two files need each other's stock, one owns it.
- Component names are unique across the cell.
- One owner each for a protein's synthesis and its degradation. If a `Translation` makes a protein, do not add `synthesis(...)` as well.
- Give rates explicit units, and avoid dividing by an amount that can be zero.
- A file whose name starts with `_` is set aside and is not loaded.
