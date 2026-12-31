# Find work by gene or protein

Start with the [gene index](genes-work.tsv.gz) or the [protein index](proteins-work.tsv.gz). Search by exact versioned locus or by accession before adding a second copy of a molecule. A gene can encode several chains and a protein can appear in several assemblies.

```sh
python3 scripts/human_work.py genes-work symbol=GCK
python3 scripts/human_work.py proteins-work accession=P35557
python3 scripts/human_work.py owners-files accession=P35557
python3 scripts/human_work.py reactome-participants namespace=UniProt accession=P35557
python3 scripts/human_work.py event-files event_id=R-HSA-170825
```

For example, GCK has 14 transcript records, nine starts, 21 introns counted by unique junction and ten local splice comparisons. Two starts coincide with both a capped end and a registry element. The 91 reported pairs naming GCK as the target include indirect and uncertain evidence. The count cannot tell you which input controls the liver promoter. See [the GCK example](sites.md) for the distinction.

## Loci

The index retains all 78,941 [GENCODE 50 loci](genome.md) in source order. `gene_id` distinguishes same-name genes.

* [Start counts](sites.md) distinguish element overlap, peak overlap and exact peak matches. [Splice choices](junctions.md) count local comparisons across first, last, internal and continuous spans. To retrieve the paths use the suffix in `junction_shard`, for example `junctions-paths-b` for GCK.
* [Regulatory pairs](regulation.md) are counted per endpoint. A unique target can have an unresolved regulator. A self-regulating gene can occur in both columns. The ambiguous columns count multiple locus matches separately. Unmatched labels remain in the source inventory.
* The [Human Protein Atlas](expression.md) supplies numbers of reported cell-type labels and reported zeros. Blank fields preserve the absence of a match. Zero RNA in a sample cannot settle protein abundance or activity.
* [Reviewed protein accessions](functions.md) come from the HGNC identifier join. Exact single-locus and multi-locus mappings have separate pipe-delimited lists. There are 19,905 loci with a single-locus accession and 349 loci with a possible shared accession. These groups can overlap. RNA-only products need no protein match.

## Proteins

The index retains all 20,429 reviewed accessions. Counts reflect the specific sources and joins below. A zero means no matching entry in that search. It cannot establish a biological absence.

* [Reactome events](participants.md) count distinct IDs reached by an exact accession on a direct or component path. A possible event requires a path through an alternative and no direct or component path to that event. Isoform suffixes remain distinct.
* [Complex Portal assemblies](complexes.md) use the explicit parent accession in the component records. Curated and predicted tracks stay separate. The assembly count omits alternative members listed only in the options table.
* [Annotated protein features](modifications.md) count the retained entries, including chain boundaries. A feature may apply only to a particular molecular form.
* [Source leads](owners.md) provide navigation to an existing implementation. Search the [event citation table](event-files.md) as well. Read the local owner before changing a stock.

## Rebuild

After building the linked source tables, run the following from the repository root.

```sh
python3 scripts/human_gene_index.py docs/human-work
python3 scripts/human_protein_index.py docs/human-work
```

The linked pages identify releases, download locations, credits and changes. These indexes aggregate their counts by exact identifier. FANTOM5 © RIKEN under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). The gene index includes [TRRUST-derived pair counts](regulation.md) and is shared under [CC BY-SA 4.0](https://creativecommons.org/licenses/by-sa/4.0/).
