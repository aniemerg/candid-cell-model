# Which samples support a start?

Look up a gene and one or more exact labels or library IDs from the [sample index](cage-samples.tsv). The lookup displays each peak once per locus, even if multiple same-strand starts fall inside the peak. Each number is a raw tag count for the **whole peak**. The representative base is a coordinate for comparison with GENCODE. It does not identify the precise origin of every tag.

```sh
python3 scripts/human_gene.py GCK --cage Hepatocyte --cage 'liver, adult' --cage 'pancreas, adult'
python3 scripts/human_gene.py INS --cage CNhs11756
python3 scripts/human_gene.py HBB --cage 'liver, fetal'
```

## A worked example at GCK

The [GCK locus](sites.md) has nine distinct annotated starts. Two match representative FANTOM5 bases on the minus strand. These are the counts in the five selected libraries.

| Library | Sample label | Mapped tags in library | hg_83857.1 at 44,159,281 | hg_83859.1 at 44,189,438 |
| --- | --- | ---: | ---: | ---: |
| CNhs12340 | Hepatocyte | 2,305,396 | 5 | 0 |
| CNhs12349 | Hepatocyte | 2,149,574 | 1 | 0 |
| CNhs12626 | Hepatocyte | 3,589,381 | 3 | 0 |
| CNhs10624 | liver, adult | 12,532,192 | 2 | 0 |
| CNhs11756 | pancreas, adult | 4,798,845 | 0 | 1 |

The hepatocyte observations support investigating the lower-coordinate promoter in liver. A single tag in whole pancreas cannot identify a pancreatic cell type. The upper-coordinate start is shared by six annotated transcripts. [Human first-exon studies](https://pubmed.ncbi.nlm.nih.gov/1354840/) provide independent evidence for distinct hepatic and endocrine transcripts. Neither assay specifies all promoter partners or the initiation rate for the cell being modeled.

In particular, keep all three cases distinct.

* A zero means no tag was counted in that peak in that library. Read depth and cell composition matter.
* A start without a matching peak lacks a measurement in this lookup. There is no zero assigned.
* A library outside the [selection](cage-samples.md) has no column in this extract. Its source key is retained.

## Retrieve any peak

The four tables cover all 209,911 [recommended peaks](promoters.md) and 597 selected libraries from 590 source samples. They include unassigned peaks and peaks without a GENCODE start. Of these libraries 418 are primary-cell preparations and 179 are tissues. The selection is for comparing contexts. It does not exclude other cell states from the human model.

| GRCh38 chromosomes | Table | Peaks |
| --- | --- | ---: |
| 1–4 | [cage-counts-a](cage-counts-a.tsv.gz) | 57,601 |
| 5–9 | [cage-counts-b](cage-counts-b.tsv.gz) | 50,200 |
| 10–15 | [cage-counts-c](cage-counts-c.tsv.gz) | 50,429 |
| 16–22, X, Y and M | [cage-counts-d](cage-counts-d.tsv.gz) | 51,681 |

```sh
python3 scripts/human_work.py promoters tss_id=hg_83857.1 --select tss_id,chrom,strand,rep_start0
python3 scripts/human_work.py cage-counts-b tss_id=hg_83857.1 --select tss_id,CNhs12340,CNhs12349,CNhs12626
python3 scripts/human_work.py cage-counts-depth library_id=CNhs12340
```

## Attribution and rebuild

**FANTOM5 © RIKEN licensed under CC Attribution 4.0 International**. See the [archive terms](https://dbarchive.biosciencedbc.jp/en/fantom5/lic.html), [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/) and [promoter atlas](https://doi.org/10.1038/nature13182). These tables select columns from the hg38_v7 phase 1 and 2 raw matrix, shorten identifiers and split rows by chromosome. [Library depths](cage-counts-depth.tsv) retain the separate 01STAT:MAPPED values. No pooling or normalization was applied.

After rebuilding the [sample crosswalk](cage-samples.md) and [promoters](promoters.md), reuse the same source directory containing the counts file from the [manifest](promoters-sources.tsv). Run `python3 scripts/human_cage_counts.py "$source_dir"` with Python 3.11 or newer.
