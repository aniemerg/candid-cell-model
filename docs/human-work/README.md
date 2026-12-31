# What can I add to the human cell?

Choose a process in **any human cell type or state**. [Start with a specific extension outside the current batch](pickup.md). [Browse the 29 pathway work lists on GitHub](topics.md), [find a cell type](cell-links.md) or [look up a gene or protein](gene.md). Keep evidence for the mechanism separate from evidence that a particular cell has the required molecules in the right place at the right time. An unknown amount stays unknown. A measured absence in one context leaves the rule available to other cells.

| Work list | What to pick up | What should change in the cell |
| --- | --- | --- |
| [Genome](genome.md) | 78,941 versioned loci and 646,577 transcripts, including noncoding and mitochondrial products | The available template, start, processing path or mature product |
| [Start positions and overlapping evidence](sites.md) | 390,364 combinations of locus and stranded start | Establish which first exon, binding site and transcript the cell uses |
| [Alternative splicing](junctions.md) | 711,654 junctions and 400,550 comparisons of alternative exon paths | Resolve splice choice and what happens to each product |
| [Capped RNA starts](promoters.md) | 209,911 FANTOM5 peaks across 1,829 human sample columns | An evidence-backed start with the right transcript and context |
| [Capped ends by sample](cage-counts.md) | 597 primary-cell and tissue libraries across all 209,911 peaks | Check which samples supply evidence for each promoter and where a peak spans multiple starts |
| [Enhancer predictions](distal.md) | 621,859 distinct prediction keys from six primary-cell contexts | Seek evidence for which target, if any, responds to a distal site |
| [Chromatin](elements.md) | 2,348,854 candidate elements across human biosamples | The accessibility of a supported site or the recruitment of a specific regulator |
| [Transcription](regulation.md) | 230,518 distinct regulator–target label pairs across two sources | An initiation request after accounting for partners, conflicting evidence and release |
| [Human protein hormones](ligands.md) | 92 hormone records and 213 directed gene pairs listed by two sources | Resolve the mature product, receptor subunits, receiving tissue and downstream signal |
| [MicroRNA targets](mirna.md) | 1,835 candidate pairs with binding or silencing claims, plus 258 broader associations | A change in message stability or translation through the appropriate RNA complex |
| [Processing and modifications](modifications.md) | 129,525 protein features, including cleavage products, modifications and covalent links | A precursor to product transition or a change in activity or location |
| [DNA replication](replication.md) | 320,748 candidate origins, 3,141 initiation zones and 172,527 cell-specific timing profiles | How template dosage and exposed DNA change as forks progress |
| [Pathways and physical forms](reactome.md) | 19,235 human entries across [29 branches](topics.md), including 16,332 reaction-like events | A change of state with a shared input and a downstream consumer |
| [Metabolism](metabolism.md) | 12,677 reaction columns, including transport and exchange | Joint substrate use and product formation in the right compartments |
| [Molecular identities](functions.md) | 45,633 HGNC records and 20,429 reviewed human protein accessions | An identified RNA, chain, processed product or assembly with one owner |
| [Functions and locations](go-index.tsv) | 18,024 terms with positive direct human annotations, including evidence on RNA, isoforms and complexes | An overlooked molecular action, location or requirement |
| [Molecules in reactions](participants.md) | 13,492 human events with links to UniProt or ChEBI | A specific input, output, active unit or complex assembly |
| [Complex assembly](complexes.md) | 2,518 curated assemblies and 15,282 separately labeled predictions | Limited component availability, assembly, action and release |
| [Event citations in code](event-files.md) | Search 13,515 physiological events by Reactome ID | Follow a reference to its actual mechanism before adding another |
| [Existing code](owners.md) | Search all reviewed proteins for candidate files and imports | Identify the existing owner before extending a pathway |
| [RNA measurements](expression.md) | 20,162 genes across 154 HPA cell-type labels | Context evidence with reported zeros and unreported values kept separate |
| [Protein measurements](protein-context.md) | 1,197,841 immunohistochemistry annotations across 274 normal human tissue and cell contexts | Check which protein and subcellular structure the staining supports before assigning an action |
| [Development](development.md) | 239 stage terms and 2,456 early anatomical entities | Identify when a state first occurs and what changes as a cell differentiates |
| [Cell-specific promoter leads](cell-links.md) | 3,011 cell classes, 242 cell or anatomy terms for peak lookup and 115,455 candidate target rows | Distinguish sample-level evidence from predictions and investigate which start a distal element affects |
| [Cell types and states](contexts.md) | 604 classes linked to an atlas and 2,407 additional ontology candidates | A context-specific requirement, initial condition, stimulus or constraint |

Counts overlap. One process can appear in multiple pathways and one gene can produce multiple products. These are source inventories. Counting entries as distinct mechanisms, or enabling every entry at once, would overstate the biology. The [HeLa work lists](../hela-work/) and [saved behavior](../hela-goals.md) describe one application of the model.

## Pick up one change

1. Pick a stable key and a specific behavior. Name the source release, species, cell type, developmental state, compartment and relevant molecular forms. An event ID can have several parents. Use the same key across branches.
2. Search [existing contributions](../../runs/contributions/), including synonyms, reaction IDs and precursor products. Extend the existing owner when one exists. Keep synthesis, turnover, compartment transfer and enzyme use consistent.
3. Give the rule a consumer. For example, a channel can change an ion pool that another process reads. Give unknown rates and starting amounts names and units. Distinguish observations, transfers and assumptions in the code. Include the evidence that would change the rule.
4. In a contribution, state the key, what changed and whether it ran. A missing connection is different from an unknown value. A source entry does not reserve the work. If the key is absent, extend the inventory with its source and the missing behavior.

## Find work offline

[Look up one gene](gene.md) with `python3 scripts/human_gene.py INS` to see its alternative starts, RNA and protein evidence, hormone roles and candidate source files together.

Run `python3 scripts/human_work.py` to list the available tables and columns. Use exact field matches by default, `--contains` for discovery and `--limit 0` for all matches. Search results preserve ambiguous and unresolved records. Source pages above describe provenance, licenses, filters and rebuilds.

```sh
python3 scripts/human_work.py genes-work symbol=INS
python3 scripts/human_work.py proteins-work accession=P01308
python3 scripts/human_work.py transcripts symbol=INS --select transcript_id,start_id,protein_id
python3 scripts/human_work.py pairs target=INS
python3 scripts/human_work.py sites symbol=INS
python3 scripts/human_work.py junctions symbol=INS
python3 scripts/human_work.py modifications accession=P01308
python3 scripts/human_work.py expression hpa_symbol=INS --select 'hpa_symbol,pancreatic islet cells,adipocytes,podocytes'
python3 scripts/human_work.py owners-files accession=P01308
python3 scripts/human_work.py contexts --contains 'label=pancreatic'
python3 scripts/human_work.py reactome --contains 'name=proinsulin' --select event_id,name,compartments
python3 scripts/human_work.py reactome-roles event_id=R-HSA-264997
```

## Follow a project across cell types

* **Genome and chromatin.** Start with a locus or regulatory element. Distinguish genomic position, transcript boundary, chromatin evidence, functional element and local copy state. Track alleles and alternative starts when they change the product.
* **Regulation.** Seek binding and functional evidence. Identify the partners, whether activation or repression depends on them and how occupancy ends. Avoid counting an assembly again as individual regulators.
* **Signaling.** [R-HSA-162582](https://reactome.org/content/detail/R-HSA-162582) contains 2,641 reaction-like events. Follow one receptor or intracellular signal to its active form, its consumer and its reset.
* **Cell cycle.** Follow R-HSA-1640170 (474 events) and R-HSA-69306 (73 events) through licensing, sister DNA synthesis, mitotic progression or partition. Share nucleotide pools and account for quiescent and terminal states.
* **Nuclear maintenance.** Start in R-HSA-73894 (352 events) or R-HSA-4839726 (150 events). Keep unresolved lesions and stalled forks visible, and connect the repaired site to chromatin restoration.

## When a pathway list misses the biology

[Browse the other branches](topics.md) for processes such as muscle contraction, sensory perception, development and organelle maintenance. Also look across branches for quantities that event databases often leave implicit. [These open questions](phenomena.tsv) give additional starting points. The inventory can grow when a new human mechanism, molecular form or context is identified. No release establishes a final total for human biology.
