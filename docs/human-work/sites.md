# Human gene starts, capped RNA and chromatin

Start with the [gene summary](sites-genes.tsv.gz) or select a row from the [start table](sites.tsv.gz). Each row represents one versioned gene at one stranded 5′ position. A single site can serve several transcripts and one position can occur in more than one gene. The rows are candidates for assigning a mechanism. They do not set activity in any cell.

| Observation on GRCh38 | Gene–start rows |
| --- | ---: |
| All 78,941 genes, including noncoding loci and incomplete annotations | 390,364 |
| Start inside any SCREEN v4 element | 274,000 |
| Start inside a FANTOM5 robust peak on the same strand | 126,712 |
| Start exactly at the peak's single representative base | 25,315 |
| Both an exact peak match and an overlapping SCREEN element | 22,287 |

These counts overlap. There are 389,722 distinct stranded positions. Multiple genes can account for one position. Similarly the exact matches count gene–start rows here and [distinct FANTOM peaks](promoters.md) in the source inventory. A blank field means the join supplied no match. Coverage varies by assay, cell type and chromosome.

## Work through a locus

```sh
python3 scripts/human_work.py sites-genes symbol=GCK
python3 scripts/human_work.py sites gene_id=ENSG00000106633.18
python3 scripts/human_work.py junctions-paths-b symbol=GCK --select transcript_id,transcript_type,intervals
python3 scripts/human_work.py pairs target=GCK
```

For raw counts in three hepatocyte libraries and two whole tissues, see the [GCK sample comparison](cage-counts.md).

GCK has nine annotated starts. Two match a representative capped end and a promoter-like element. The gene lies on the minus strand. The higher coordinate is upstream.

| GRCh38 start, zero based | Peak | Element | GENCODE transcripts starting here |
| --- | --- | --- | ---: |
| chr7, 44,189,438 | hg_83859.1 | EH38E3771081 | 6 |
| chr7, 44,159,281 | hg_83857.1 | EH38E3771058 | 1 |

[Human gene structure](https://pubmed.ncbi.nlm.nih.gov/1354840/) supports separate islet and liver first exons. [Islet and gut transcription experiments](https://pubmed.ncbi.nlm.nih.gov/12540614/) and [hepatic regulation studies](https://pubmed.ncbi.nlm.nih.gov/18805788/) motivate distinct mechanisms. The exact match alone cannot assign the tissue, distinguish the six upstream transcripts or determine a binding rate. One useful extension would identify when the minor liver cassette exon is included and what happens to its product.

## Join and rebuild

The [builder](../../scripts/human_sites.py) uses all [GENCODE 50 transcripts](genome.md), [ENCODE SCREEN v4 intervals](elements.md) and [FANTOM5 robust CAGE peaks](promoters.md). Those pages give the input sources, attribution and rebuild instructions. Run `python3 scripts/human_sites.py docs/human-work` after building the three inventories.

The GENCODE key is the pair of `gene_id` and `start_id`. Positions use zero-based, half-open intervals on the same contig. Peaks require matching strand. A peak with a multi-base representative interval can match by overlap only. SCREEN intervals are unstranded. Semicolons separate IDs. The `element_classes` list is parallel to `elements`. `incomplete_count` counts transcripts flagged `mRNA_start_NF`. The summary's `n_starts_without_nf` counts positions with at least one transcript lacking the flag, without guaranteeing that it is complete. No neighborhood radius, peak-to-gene assignment, expression cutoff, transcription factor assignment or cell-line filter enters this calculation.
