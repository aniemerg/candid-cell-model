# Human microRNA regulation

Choose a [microRNA](mirna-index.tsv) or [cell context](mirna-contexts.tsv), then follow the [pair](mirna.tsv) to its [individual claims](mirna-claims.tsv.gz). The unit of work is a human RNAcentral accession and an exact target identifier. Keep tissue, cell state, transcript, assay and evidence specific to each claim.

For example, `URS000001C659_9606/UniProtKB:P36897` links hsa-miR-135b-5p to TGFBR1. GOA lines 197 and 203 record base-pair repression and translation inhibition in embryonic stem cells (`CL:0002322`). Both cite [one study of human neuroectoderm development in vitro](https://pmc.ncbi.nlm.nih.gov/articles/PMC4198029/). Resolve which transcript carries the relevant region and whether the two RNAs coexist at the stage being modeled. Transfer to native human cells and the effect size remain open.

```sh
python3 scripts/human_work.py mirna-claims 'pair_id=URS000001C659_9606/UniProtKB:P36897'
python3 scripts/human_work.py go-rna source_line=203
python3 scripts/human_work.py mirna-claims cl_id=CL:0000182 category=mrna_destabilization
```

## Coverage

Among 552 human RNAcentral miRNA subjects, 359 have binding or silencing annotations with a named human input. These give **1,835 candidate pairs** spanning 796 target IDs and 1,007 publications. Of these pairs, 665 have an explicit cell class on a binding or silencing claim. An additional 258 pairs have only broader expression associations. One miRNA has only such associations and 192 lack any retained pair. The inventory covers GOA curation, with no assumption of a complete human target set. For 31 subjects the source supplies the accession in the symbol field.

| Pair profile | Pairs | Interpretation |
| --- | ---: | --- |
| `both` | 1,682 | Binding molecular function and silencing biological process annotations |
| `binding_mf` | 11 | Binding function without a separate silencing process assertion |
| `silencing_bp` | 142 | Silencing process with binding unresolved here |
| `expression_only` | 258 | Positive or negative expression association, potentially indirect |

Profiles summarize across studies and contexts. Establish co-occurrence by returning to the individual claims. The [UCL curation guide](https://www.ucl.ac.uk/population-health-sciences/cardiovascular/research/research-department-preclinical-and-fundamental-science/functional-gene-annotation/microrna-annotation) and [Huntley et al.](https://pmc.ncbi.nlm.nih.gov/articles/PMC4836642/) explain why molecular binding and downstream changes require separate evidence.

- `GO:1903231` specifies base-pair repression. `GO:0003730` and `GO:1990715` specify binding to an mRNA 3′ UTR or coding region. Binding alone leaves the cellular outcome open.
- `GO:0035195` specifies miRNA-mediated silencing, `GO:0035278` translation inhibition and `GO:0035279` mRNA destabilization. `part_of_silencing` retains those qualifiers on another assertion without counting an additional process observation.
- `GO:0010629` and `GO:0010628` describe negative and positive regulation of expression. Preserve the original relation, including upstream effects. A change in expression can involve intermediates.

## Provenance and grouping

The [builder](../../scripts/human_mirna.py) selects RNAcentral `miRNA` records with the sole taxon `taxon:9606`, an accession ending in `_9606`, positive assertions of the eight terms above, experimental [GO evidence](https://geneontology.org/docs/guide-go-evidence-codes/) and a PMID. The observed codes are IDA (direct assay), HDA (high-throughput direct assay), IMP (mutant phenotype) and IGI (genetic interaction). These codes describe support for each GO assertion. They do not independently establish physical binding. Check the paper for any use of cell models or other organisms before inferring normal human biology.

Only `has_input` on the qualifying assertion supplies a target. UniProtKB identifiers designate target gene products in the annotation convention. Match reviewed human accessions or exact human GOA forms, human Ensembl gene IDs in GENCODE 50, or human GOA RNAcentral accessions. Of 4,738 input occurrences, 11 lack an exact match in these human tables and are omitted. No suffix stripping, name matching or cross-species transfer is used. The optional `genes` field carries versioned GENCODE matches by HGNC or Ensembl ID. Several identifiers may refer to a single locus. Target isoforms and binding sites remain unresolved.

The 4,727 retained claims trace to 3,835 lines and 1,017 distinct PMIDs. Their IDs encode the GOA release date, RNA file, one-based line, [extension branch and input number](https://geneontology.org/docs/go-annotation-file-gaf-format-2.2/). Pipe-separated source branches remain separate statements. Comma-separated conditions within a branch apply together. Two inputs in one branch stay linked by their line and branch. Read the full extension and `with_from` via [go-rna](go-rna.tsv.gz). Four repeated entries point to their first `claim_id` via `repeat_of`, matching the pair, complete branch, term, relation, evidence, reference, supporting IDs, curator group and date. All counts retain repeats except distinct line, pair, subject and reference counts. Repeated annotations or different terms from a single paper cannot establish replication.

Only explicit `occurs_in` qualifiers supply CL and UBERON identifiers. Of 4,727 claims, 1,422 carry CL qualifiers and 198 carry anatomy qualifiers. The [context index](mirna-contexts.tsv) preserves compound restrictions together, with parallel pipe-separated fields, and a blank row for claims lacking CL. It covers 109 distinct CL identifiers. Two remain unplaced in the [human cell inventory](contexts.md). `atlas_scope` describes the class's atlas coverage alone. Counts apply within each group and overlap across groups. A blank cell class leaves context unknown.

## Rebuild and credit

Run `python3 scripts/human_mirna.py` from the repository root. It reads the checked-in [GOA and identifier files](functions.md), [genes](genome.md) and [cell contexts](contexts.md). No external data transfer is required. The [upstream builder](../../scripts/human_functions.py) pins the 2 December 2026 [EMBL-EBI GOA human](https://ftp.ebi.ac.uk/pub/databases/GO/goa/HUMAN/) files and UniProtKB 2026_04. This index selects and groups fields from those sources. Credit the cited studies, [Gene Ontology Consortium](https://geneontology.org/docs/go-citation-policy/), [UniProt Consortium](https://www.uniprot.org/help/license), Cell Ontology and the [atlas contributors](contexts-sources.tsv). Their attribution and release terms are linked in the source inventories. Per the [GOA README](https://ftp.ebi.ac.uk/pub/databases/GO/goa/HUMAN/README),

> GOA - GO Annotation
> Copyright 2018 (C) The European Bioinformatics Institute.
> This README and the accompanying databases may be copied and
> redistributed freely, without advance permission, provided that this
> copyright statement is reproduced with each copy.
