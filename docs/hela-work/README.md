# Work on the shared HeLa cell

See the [human work lists](../human-work/) for all cell types and states. This page keeps the original HeLa examples.

Choose a gene, regulator–target pair or biological step below. Each table gives a stable key for a branch or issue. To avoid overlap, name the key, the evidence you will add and the shared quantity that will change. A gene and its alternative starts can support several independent tasks. Use a versioned transcript or an assembly, chromosome, strand and coordinate to distinguish them.

| Starting scope | Work to pick up |
| --- | --- |
| [Genome and chromatin](genome.md) · [table](genome.tsv) | Resolve missing transcripts and alternative starts. Link a verified site to local access and initiation. |
| [Transcription](regulation.md) · [table](regulation.tsv) | Resolve a signed link to a promoter, partner or repressor. Keep gene-level evidence separate. |
| [Signaling](signals.md) · [table](signals.tsv) | Follow one of 15 inputs to an active form, its consumer and its termination. |
| [Cell cycle](cycle.tsv) | Take one of six transitions, from cyclin-dependent commitment to partition. |
| [Maintenance](maintenance.tsv) | Take one of six repair routes, including its unresolved intermediates. |

These tables freeze the original HeLa subset. They are independent of the [demonstrated behavior](../hela-goals.md) in the saved run. A proposed connection or an identifier alone earns no mechanistic coverage. Check current work before taking a row. Smaller tasks in the final columns remain useful even after a first rule exists.

## Where to start

This branch carries the inventory only. Owner names and optional switches describe the integration snapshot. Some modules have yet to reach the public branch. You can work directly from the tables and the public cell interfaces. Use a task ID to keep the same claim across versions.

The current integration work covers the shared rule for each process, versioned transcript joins, local accessibility and a first set of promoter and signed interactions. **Available now** are individual `unresolved` transcript cases, HeLa locus copy-number evidence, resolving specific peaks to functional sites, the alternatives in `further_work`, and the refinements to S01–S05. For example, take `G.KLF4` for a missing transcript or `M03` for mismatch-specific recognition. Include what changes in the cell and who reads it.

## Shared ownership

Use the saved pulse cohorts as the original stock index. In the cycle and maintenance tables, `live_inputs` names existing cohorts, without claiming the required form is active. `needed_participants` lists selected proteins missing from that index. Check for subsequent additions before supplying them. Retain the existing synthesis, clearance and compartment owners. In particular, connect to the live CCND1 supply after FOS and JUN regulation. Keep firing and DNA progress with the cycle, stall and restart with repair, and count each strand-break outcome once. Restore local chromatin through a shared histone deposition step with PCNA and CAF-1 (CHAF1A, CHAF1B, RBBP4). The evidence for this step is strongest for excision repair. Flag extensions to other routes.

For each change name the source, species, cell context, compartments, units and unknown values beside the rule. Explain what supplies and removes each changing amount and which existing process reads it. Preserve the distinction between general human biology and evidence in this cell line. Use one combined request for each transcript entering the shared RNA pathway. Keep unresolved inputs visible. Model contributions require no new tests. Say whether a change was exercised.

## Evidence keys

The cycle and maintenance rows use fixed article identifiers. Find a `PMC` number in [PubMed Central](https://pmc.ncbi.nlm.nih.gov/) or a `PMID` in [PubMed](https://pubmed.ncbi.nlm.nih.gov/). These papers support pathway selection. They do not determine the active fraction, dose, copy number or kinetic parameters in HeLa. Useful entry points include [checkpoint control](https://pmc.ncbi.nlm.nih.gov/articles/PMC4990352/), [the HeLa RB caveat](https://pubmed.ncbi.nlm.nih.gov/11070078/), [fork protection](https://pmc.ncbi.nlm.nih.gov/articles/PMC8141627/), [repair pathways](https://pmc.ncbi.nlm.nih.gov/articles/PMC5474181/) and [repair-coupled histone deposition](https://pubmed.ncbi.nlm.nih.gov/14517254/).
