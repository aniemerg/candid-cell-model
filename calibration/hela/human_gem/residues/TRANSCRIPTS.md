# HeLa representative mature mRNA base counts

[`transcript_counts.csv`](transcript_counts.csv) gives integer `A,C,G,U` counts in nucleotides per mature transcript. The `accession` field is the same frozen UniProt key as in [`residue_counts.csv`](residue_counts.csv). Each row uses the exact versioned MANE Select RefSeq RNA transcript assigned in the frozen `refseq_exact` and `canonical_identity=yes` set. The counts cover the spliced transcript, including the coding region and both annotated untranslated regions. FASTA `T` is counted as RNA `U`. Introns, the capped guanosine, post-transcriptional poly(A) and RNA modifications are outside these counts. [Frozen accession-to-transcript mapping](../../data/codon_use/counts.csv.gz), [MANE transcript selection and boundaries](https://www.ncbi.nlm.nih.gov/refseq/MANE/)

All 9,421 selected accessions resolved to distinct versioned RNA records. There were no ambiguous bases or mismatches. For every row, the transcript is at least as long as the frozen CDS including stop, and each base count covers at least its occurrences in the eight independently counted CDS codons. The median length is 3,302 nt and the mean is 4,015 nt when each accession is counted once. The pooled nucleotide fractions are 26.64% A, 23.23% C, 24.10% G and 26.03% U. Live RNA synthesis and degradation fluxes supply their own composition weights. The other 1,052 frozen accessions and the unassigned pool have no transcript counts here. [Protein mapping coverage](README.md#coverage-and-interpretation)

The data represent reference human isoforms. HeLa-specific splice and UTR choices can change both length and composition. Using these counts for RNA production estimates the material incorporated into mature mRNA. A transcription budget that includes pre-mRNA needs intronic nucleotides and any post-transcriptionally added residues as separate costs.

## Rebuild

From the repository root, run either command. The input FASTA is processed in memory and only aggregate base counts are written. [NCBI MANE 1.5 release](https://ftp.ncbi.nlm.nih.gov/refseq/MANE/MANE_human/release_1.5/), [Morales et al., 2022](https://doi.org/10.1038/s41586-022-04558-8)

```sh
python3 -B calibration/hela/human_gem/residues/transcript_rebuild.py --fetch
python3 -B calibration/hela/human_gem/residues/transcript_rebuild.py \
  --fasta /path/to/MANE.GRCh38.v1.5.refseq_rna.fna.gz
```

| File | SHA-256 |
| --- | --- |
| MANE 1.5 `MANE.GRCh38.v1.5.refseq_rna.fna.gz` | `7280512e57fd8599ab4e3a4a2e809b7f1780c3b9e30a8ca78ca937a7d8dee98c` |
| Frozen `calibration/hela/data/codon_use/counts.csv.gz` | `fd91e3cd55eb1142a6e491abc86b85aa1f7ad0783bd6c028a08a568b67bc778c` |
| Generated `transcript_counts.csv` | `c3013df495b52fea508a8f93977b719d671449a19329482913ca2deab4e8513f` |
