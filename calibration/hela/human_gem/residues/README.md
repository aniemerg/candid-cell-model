# HeLa representative protein residue counts

[`residue_counts.csv`](residue_counts.csv) contains one row for each of the 9,421 frozen HeLa accessions in the `canonical_identity` set. The `accession` key is the frozen UniProt accession. The next 20 columns are one-letter amino acid codes and give integer residues per newly translated chain, including the initiator methionine. A zero marks an absent amino acid in a matched sequence. An absent accession has unknown composition in this table. [Frozen mapping and codon counts](../../data/codon_use/counts.csv.gz)

The extraction follows the existing `refseq_exact` and `canonical_identity=yes` mapping to the versioned RefSeq protein in GRCh38 MANE 1.5. For each accession it checks the 20 counts sum to both the frozen and MANE-translated lengths. It also checks the N, D, H and Y counts against the sums of their two synonymous codons from the earlier CDS extraction. All 9,421 selected accessions resolved. The MANE protein file is processed in memory. The output contains only identifiers and aggregate counts. [Prior extraction and mapping method](../../data/codon_use/README.md), [NCBI MANE 1.5 release](https://ftp.ncbi.nlm.nih.gov/refseq/MANE/MANE_human/release_1.5/), [Morales et al., 2022](https://doi.org/10.1038/s41586-022-04558-8)

## Rebuild

From the cellmodel repository root, run either command. The second accepts the original compressed source file already present locally.

```sh
python3 -B calibration/hela/human_gem/residues/extract_counts.py --fetch
python3 -B calibration/hela/human_gem/residues/extract_counts.py \
  --fasta /path/to/MANE.GRCh38.v1.5.refseq_protein.faa.gz
```

| File | SHA-256 |
| --- | --- |
| MANE 1.5 `MANE.GRCh38.v1.5.refseq_protein.faa.gz` | `b12307f98481b6d8c4e17d9ecd1856ee1f64a63db6507ff7529f669e26f6f372` |
| Frozen `calibration/hela/data/codon_use/counts.csv.gz` | `fd91e3cd55eb1142a6e491abc86b85aa1f7ad0783bd6c028a08a568b67bc778c` |
| Generated `residue_counts.csv` | `8cfc5610b105ecc57303201ade9c02afc8799e2a72b812ca86f7cf48aa4fac75` |

## Coverage and interpretation

The other 1,052 frozen accessions are listed in the earlier mapping. They comprise 12 mitochondrial-genome proteins, 26 exact RefSeq cross-references that disagree with the canonical protein sequence, five gene-symbol and length-only matches, 14 ambiguous mappings and 995 other unmapped rows. Nuclear-encoded proteins targeted to mitochondria can be included because cytosolic ribosomes translate them. The assumed 25 pg of unassigned protein has no accession-level composition. [Frozen mapping and codon counts](../../data/codon_use/counts.csv.gz), [Coverage assumptions](../../data/codon_use/README.md)

Under the frozen HeLa weights, the selected accessions account for 50.99 of 54.85 billion assigned cytosolic residues synthesized per cell per hour (92.96%) and 19.22 of 20.70 billion assigned residues degraded per cell per hour by intrinsic turnover (92.85%). Each weight is the corresponding frozen chain flux times the chain length. Turnover excludes growth dilution. Within the matched set, glutamine and glutamate represent 4.14% and 7.77% of residues synthesized, and 4.13% and 7.79% of residues in chains degraded. Any recoverable amount depends on subsequent recycling assumptions. [Frozen HeLa chain fluxes](../../frozen/turnover/maintenance.csv.gz)

These compositions come from representative human isoforms. HeLa-specific sequence variation, isoform proportions, cleavage and residue modifications can change synthesis or recycling demands. The weights summarize inferred HeLa synthesis and turnover in the frozen baseline. They should be updated from the live model when computing fluxes under changed conditions.
