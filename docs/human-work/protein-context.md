# Protein staining in normal human tissues

Select a [tissue and cell context](protein-context-index.tsv), find [protein annotations](protein-context.tsv.gz) and use the [gene index](protein-context-genes.tsv.gz) to locate candidate protein records. The source is the [Human Protein Atlas (HPA) 25.1 normal-tissue immunohistochemistry resource](https://v25.proteinatlas.org/humanproteome/tissue/data), using Ensembl 109.

For example, [SLC9A3 in kidney](https://v25.proteinatlas.org/ENSG00000066230-SLC9A3/tissue/kidney) has an Enhanced profile. HPA reports High staining for proximal tubule microvilli on line 72963 and Not detected for the cell body on line 72962. A contributor could follow candidate accession `P48764` to establish membrane orientation and the native molecular partners. Estimating the active fraction and transport rate requires separate evidence.

```sh
python3 scripts/human_work.py protein-context gene_stable_id=ENSG00000066230 tissue=Kidney
python3 scripts/human_work.py protein-context-index context_id=IHC25.1.1162
python3 scripts/human_work.py protein-context-genes gene_stable_id=ENSG00000066230
```

## What was reported

HPA provides 1,197,841 annotations for 13,478 genes in 274 named contexts. A context is the exact combination of tissue, IHC tissue name and annotated cell label. The file contains 59 named tissues, 65 IHC tissue names and 151 distinct cell labels. Retain qualifiers such as Skin 1 and Skin 2. A few cell labels specify structures such as microvilli or ciliary rootlets. Most identify a cell population without subcellular detail.

| HPA level | Records | Interpretation |
| --- | ---: | --- |
| High / Medium / Low | 140,875 / 303,452 / 184,160 | Qualitative expression categories |
| Not detected | 569,065 | Explicit annotation under the source conditions. Biological absence remains unresolved. |
| Ascending / Descending | 188 / 90 | Enterocyte spatial gradient labels. Keep separate from staining levels. |
| Not representative | 11 | Unusable for a level assignment |
| N/A | 1,834 | Additional gene records lacking a named tissue, cell or level. These retain blank context IDs. |

An omitted gene and context combination has no record. Coverage varies across panels. The [HPA methods](https://v25.proteinatlas.org/humanproteome/tissue/method/ih%2Bimaging) describe antibody staining, intensity and fraction of cells stained. Curators also consider RNA and prior protein characterization. The resulting profiles provide antibody-based evidence with some dependence on RNA information. They cannot establish concentrations, isoform localization, activity or kinetic parameters.

`reliability` is HPA's assessment of the entire gene profile. Among all 15,312 genes there are 3,937 Enhanced, 1,663 Supported, 5,555 Approved and 4,157 Uncertain. Every category is retained. A single gene's repeated reliability labels describe one assessment. The input contains aggregate normal-tissue annotations only. Normal morphology leaves individual health status open. No patient records, images, disease panels or cell lines are included.

## Keys and joins

- `source_line` is one-based, counting the header. `context_id` combines the HPA release with the first source line naming that exact triple. Use the gene stable ID and context ID together for a named record.
- The context index shows HPA organ labels from the standard, additional-tissue and extended-annotation catalogs. Matches require identical tissue names and case-insensitive cell labels. Twenty-eight contexts occur in multiple catalogs, so the index retains separate columns. A catalog match alone cannot identify the panel used for a particular gene.
- The gene index links stable Ensembl IDs to [GENCODE 50](genome.md). Three IDs remain unmatched. It preserves HPA and GENCODE names separately. `uniprot_candidates` lists all [reviewed human accessions](functions.md) linked via `genes_by_hgnc` to that versioned gene. There are 193 genes without a candidate and 31 with multiple candidates separated by pipes. The antibody annotation remains at gene resolution.

## Rebuild and attribution

Credit the [Human Protein Atlas](https://www.proteinatlas.org/) and [Uhlén et al., Science (2015)](https://doi.org/10.1126/science.1260419). HPA's [licence and citation guidance](https://v25.proteinatlas.org/about/licence) applies [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/) to its database contributions and identifies separate terms for third-party material. This inventory adds row keys, coverage counts and identifier matches to the [normal IHC data](https://v25.proteinatlas.org/download/tsv/normal_ihc_data.tsv.zip).

Run the [builder](../../scripts/human_protein_context.py) from the repository root. It verifies SHA-256 for the four downloaded ZIP files and reads the checked-in gene and protein indexes.

```sh
source_dir=$(mktemp -d)
for table in data cell_types at_cell_types ea_cell_types; do
    file="normal_ihc_${table}.tsv.zip"
    curl -fsSL "https://v25.proteinatlas.org/download/tsv/$file" -o "$source_dir/$file"
done
python3 scripts/human_protein_context.py "$source_dir"
```
