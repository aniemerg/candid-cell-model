# Human-GEM genes and frozen HeLa protein accessions

[`mapping.csv`](mapping.csv) contains one row per upstream Ensembl gene, sorted by Ensembl ID. An assigned `accession` refers to a unique accession in the frozen HeLa turnover table and appears at most once in the mapping. The original Ensembl IDs remain the keys for Human-GEM gene rules. Unresolved rows have a blank `accession`. The mapping describes identifier evidence and gives no information about how much enzyme is active or which compartment contains it. [Frozen HeLa turnover table](../../../frozen/turnover/maintenance.csv.gz)

| `match` | Rows | Evidence |
| --- | ---: | --- |
| `uniprot_exact` | 1,951 | One upstream UniProt accession matches a frozen row. |
| `symbol_proxy` | 1 | No direct accession overlap. An identical symbol identifies one frozen protein as a proxy. |
| `ambiguous_uniprot` | 1 | MOCS2 matches both O96007 and O96033. |
| `shared_frozen_accession` | 2 | CKMT1A and CKMT1B both claim the P12532 frozen protein group. |
| `missing` | 904 | No direct or exact-symbol candidate in the frozen table. |

The match first takes the intersection of upstream UniProt accessions and frozen keys. When that intersection is empty, it checks exact case-sensitive equality between the upstream symbol and frozen gene labels. Semicolon-delimited gene groups are parsed into candidate labels. Assignments to unresolved groups and equally strong competing accessions stay blank. The sole proxy is POLR2A, whose upstream accession is A0A6Q8PGB0 and whose frozen row is P24928. The evidence columns expose direct and symbol candidates even where `accession` is blank.

Upstream aliases explain four direct matches with different frozen symbols. They pair SLC67A1 with SLC22A18, ASPNAT with NAT8L, COXFA4 with NDUFA4 and POFUT4 with FUT11. `symbol_evidence=upstream_alias` records the annotation. An alias by itself does not establish a match. No inference uses transcript IDs or unversioned isoform substitutions.

## Source and rebuild

Human-GEM v2.2.0, revision `142eb12c093b8c713967de3b3699e7a6d9196f13`, is maintained by the Human-GEM contributors under CC BY 4.0. This derivative retains the Ensembl, symbol and UniProt annotations from `model/genes.tsv` and adds frozen HeLa mappings and evidence fields. The local source matched the pinned GitHub download byte for byte, and all 2,859 Ensembl gene and symbol pairs matched the same revision's `Human-GEM.mat`. [Pinned gene annotations](https://raw.githubusercontent.com/SysBioChalmers/Human-GEM/142eb12c093b8c713967de3b3699e7a6d9196f13/model/genes.tsv), [Human-GEM release](https://github.com/SysBioChalmers/Human-GEM/releases/tag/v2.2.0), [upstream license](https://github.com/SysBioChalmers/Human-GEM/blob/142eb12c093b8c713967de3b3699e7a6d9196f13/LICENSE.md), [Robinson et al. 2020](https://doi.org/10.1126/scisignal.aaz1482)

From the cellmodel repository root, pass the published `genes.tsv` to the rebuild script. Use `--mat /path/to/Human-GEM.mat` to repeat the annotation comparison with SciPy. The TSV join itself uses only the Python standard library. [Pinned MAT source](https://raw.githubusercontent.com/SysBioChalmers/Human-GEM/142eb12c093b8c713967de3b3699e7a6d9196f13/model/Human-GEM.mat)

```sh
python3 -B calibration/hela/human_gem/genome_data/genes/rebuild.py --genes /path/to/genes.tsv
```

| File | SHA-256 |
| --- | --- |
| `genes.tsv` | `fef873bc00b86b254ee3ecd72270c52be7f2e5ba4dc8b8e2ce44f40462be74ab` |
| `Human-GEM.mat` | `168b2aad3cdb25a2ecebf04989ae683b570dcbf817afe2f22bb94705a2e4745d` |
| Frozen `maintenance.csv.gz` | `734da5ec1965635b572e640483a31838583fed1a7efd6aea2802e723d246a0c3` |
| Generated `mapping.csv` | `b202b89020e054bba1314f10c923df5c6db924079d18de177ea842f23dd6b327` |
