# Reference composition for RNA and protein demand

[rrna_counts.csv](rrna_counts.csv) counts the base composition of one reference copy of each mature human cytosolic rRNA. The `species` column names the rRNA species. The 18S is in the 40S subunit, and 28S, 5.8S and 5S are in the 60S subunit. The counts represent the encoded nucleotide precursors before chemical modification. They therefore account for retained mature rRNA. Precursor spacer synthesis, processing losses, variant expression and modification costs require separate terms. These are versioned human reference sequences, applied here as representative HeLa composition. [Human ribosome reference mapping](https://doi.org/10.1093/nar/gkac484), [human rRNA processing](https://doi.org/10.3390/biom8040123)

| RNA species | NCBI RefSeq | Length (nt) |
| --- | --- | ---: |
| 18S | [NR_003286.4](https://www.ncbi.nlm.nih.gov/nuccore/NR_003286.4) | 1869 |
| 28S | [NR_003287.4](https://www.ncbi.nlm.nih.gov/nuccore/NR_003287.4) | 5070 |
| 5.8S | [NR_003285.3](https://www.ncbi.nlm.nih.gov/nuccore/NR_003285.3) | 157 |
| 5S | [NR_023363.1](https://www.ncbi.nlm.nih.gov/nuccore/NR_023363.1) | 121 |
| One of each | | 7217 |

The versioned records give a combined 1,268 A, 2,272 C, 2,459 G and 1,218 U per cytosolic ribosome. The 5070-nt 28S refers to the selected RefSeq. An LC–MS analysis used a 5064-nt 28S, illustrating a between-source length difference. [Human 80S modification mapping](https://pmc.ncbi.nlm.nih.gov/articles/PMC6182160/)

[mitochondrial_counts.csv](mitochondrial_counts.csv) counts the canonical encoded translation products for the 12 rows whose gene begins `MT-` in [frozen maintenance](../../frozen/turnover/maintenance.csv.gz). The rebuild checks exact accession, primary gene name, reviewed status, human taxonomy (9606), unambiguous residue alphabet and exact sequence length against the `aa` field in [frozen abundance](../../frozen/abundance/copies.csv.gz). A discrepancy leaves the count fields blank. All 12 matched in UniProtKB release 2026_04. The counts retain the encoded initiator residue for synthesis accounting. The table uses the frozen panel membership, and MT-ND4L is outside that panel. [UniProtKB API and database attribution](https://www.uniprot.org/api-documentation/)

| Accession | Gene | Length (aa) | UniProt sequence version |
| --- | --- | ---: | ---: |
| P00156 | MT-CYB | 380 | 2 |
| P00395 | MT-CO1 | 513 | 1 |
| P00403 | MT-CO2 | 227 | 1 |
| P00414 | MT-CO3 | 261 | 2 |
| P00846 | MT-ATP6 | 226 | 1 |
| P03886 | MT-ND1 | 318 | 1 |
| P03891 | MT-ND2 | 347 | 2 |
| P03897 | MT-ND3 | 115 | 1 |
| P03905 | MT-ND4 | 459 | 1 |
| P03915 | MT-ND5 | 603 | 2 |
| P03923 | MT-ND6 | 174 | 2 |
| P03928 | MT-ATP8 | 68 | 1 |

Run `python3 -B calibration/hela/human_gem/structural_data/rebuild_counts.py` from the worktree with access to NCBI EFetch and UniProtKB. The script reads the reference sequences into memory, then writes only the aggregate CSVs and reports the UniProt release, sequence versions and match statuses.
