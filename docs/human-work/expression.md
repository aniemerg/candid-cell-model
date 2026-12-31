# Normal human cell-type RNA abundance

The [expression matrix](expression.tsv.gz) retains **3,087,080 reported gene and cell-type values** from the [Human Protein Atlas (HPA) 25.1 single-cell resource](https://v25.proteinatlas.org/humanproteome/single%2Bcell/single%2Bcell%2Btype/data). Choose a [cell type](expression-types.tsv) and an Ensembl gene. Keep the exact HPA label and release with any claim.

For example, [INS](https://v25.proteinatlas.org/ENSG00000254647-INS/single%2Bcell) has 83,209.9 nCPM for pancreatic islet cells, 0.0 for adipocytes and a blank for podocytes. The islet value summarizes a mixed endocrine population. Check the [source clusters](expression-clusters.tsv) before assigning a value to a narrower cell type.

```sh
python3 scripts/human_work.py expression gene_stable_id=ENSG00000254647 --select 'gene_id,hpa_symbol,pancreatic islet cells,adipocytes,podocytes'
python3 scripts/human_work.py expression-clusters 'cell_type=pancreatic islet cells' included=yes
```

## Reading the matrix

- Rows preserve 20,162 HPA gene IDs and names (`gene_stable_id`, `hpa_symbol`). The 154 cell columns use HPA labels verbatim. The index preserves 53 HPA groups and 15 classes. Cell Ontology mappings remain open.
- **0.0** means HPA supplied a zero at the displayed precision. It cannot establish biological absence. **Blank** means no source record for that gene and cell type. Among 3,104,948 possible entries, 747,879 are reported zeros and 17,868 are blank. The other 2,339,201 values are positive. No cutoff, transformation or imputation was applied. `n_reported` includes `n_reported_zero`. Coverage counts run across types in the matrix and across genes in the index.
- Exact stable Ensembl identifiers link 20,154 rows to [GENCODE 50](genome.md), which supplies the versioned `gene_id`, `symbol` and `gene_type`. The [mapping exceptions](expression-mapping.tsv) preserve eight unmatched genes and 226 symbol differences. A stable ID match leaves transcript identity and annotation changes unresolved. Genes absent from HPA have no measurement here.

## Origin and limits

HPA [summarizes 34 healthy tissue types](https://v25.proteinatlas.org/humanproteome/single%2Bcell/single%2Bcell%2Btype/method) in [36 dataset entries](expression-datasets.tsv), including 28 single-cell and eight single-nucleus RNA datasets. The `tissue` field links cluster records to techniques, data sources and PubMed IDs. The pair `tissue` and `cluster` identifies a cluster. HPA used GRCh38.p13 and Ensembl 109 for its alignment workflow, with preprocessed counts for brain and kidney.

HPA's [transcriptomics methods](https://v25.proteinatlas.org/humanproteome/single%2Bcell/single%2Bcell%2Btype/method/transcriptomics) describe averaging counts within clusters, scaling the protein-coding gene panel to counts per million and normalizing by the trimmed mean of M-values (TMM). The resulting unit is **nCPM**. HPA assigned a factor of one for erythrocytes and platelets. Clusters were weighted by size within each dataset, then cell-type profiles were averaged across datasets.

HPA flagged 1,014 of 1,175 clusters for aggregation. Its filters address mixed or uncertain labels, small populations and low gene coverage, with exceptions for rare types. We preserve all flags and reliability labels. Only included clusters contribute to the index's tissue lists and totals of cells or nuclei. These totals describe the source populations, with no per-gene sample sizes or independent donor counts. The matrix supplies neither tissue-specific values within pooled types nor individual cell distributions. RNA abundance alone leaves protein levels, activity and kinetic rates unknown.

## Rebuild and attribution

Credit the [Human Protein Atlas](https://www.proteinatlas.org/), [Karlsson et al., Science Advances (2021)](https://doi.org/10.1126/sciadv.abh2169) and the relevant [source studies](expression-datasets.tsv). The [HPA licence](https://v25.proteinatlas.org/about/licence) covers its database contributions under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/) and identifies separate terms for third-party material. This inventory pivots the [published type summaries](https://v25.proteinatlas.org/download/tsv/rna_single_cell_type.tsv.zip), adds gene matches and coverage counts, and indexes aggregate metadata.

The [builder](../../scripts/human_expression.py) pins SHA-256 for the four archived ZIP files and reads the checked-in [genes](genes.tsv.gz). Run from the repository root.

```sh
source_dir=$(mktemp -d)
for table in type type_cell_types datasets clusters; do
    file="rna_single_cell_${table}.tsv.zip"
    curl -fsSL "https://v25.proteinatlas.org/download/tsv/$file" -o "$source_dir/$file"
done
python3 scripts/human_expression.py "$source_dir"
```
