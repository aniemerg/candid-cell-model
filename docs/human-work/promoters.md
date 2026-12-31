# Human transcription start clusters

Pick a `tss_id` from [209,911 FANTOM5 CAGE peaks](promoters.tsv.gz) on **GRCh38**. The robust set combines phases 1 and 2 across human primary cells, cell lines and tissues. It covers chromosomes 1–22, X, Y and M. CAGE measures capped RNA 5′ ends. It provides evidence for initiation near a position, while the identity of the transcript, its cell type and the regulatory mechanism can remain uncertain.

See the [library crosswalk](cage-samples.md) and [sample-specific counts](cage-counts.md) to recover evidence in a named tissue or primary cell population.

## Follow a peak

Of the 209,612 peaks with a single representative base, **25,168 match a GENCODE 50 start exactly** by chromosome, strand and base. Of these, 10,111 match several transcript records. Count this as coordinate agreement only. It does not select an isoform or change the source gene assignment.

For example, `hg_115596.1` (`p1@CCND1`) spans chr11 bases [69641146, 69641164) on the plus strand. Its representative base matches three annotated [GENCODE 50](genome.md) transcripts. For a contribution, find evidence of use in a named cell type, identify the regulator and [chromatin element](elements.md), and route initiation to the supported products without counting a shared start multiple times.

```sh
python3 scripts/human_work.py promoters-genes gene_source=HGNC:1582
python3 scripts/human_work.py promoters tss_id=hg_115596.1
python3 scripts/human_work.py transcripts start_id=hg38:chr11:+:69641155 --select transcript_id,gene_id,symbol
```

## What the tables preserve

- The [recommended peaks](promoters.tsv.gz) use the release's versioned `tss_id` as the key. The two parts of BED column 4 are `source_peak` and `tss_id`. The former retains the original assembly, locus and strand. Use the separate coordinate fields for GRCh38. FANTOM5 lifted 201,295 peaks from hg19 that passed its mapping checks (`fair`) and identified 8,616 more on hg38 (`new`). Always use the BED strand for GRCh38. It differs from the original strand for 306 lifted peaks. No local coordinate conversion was applied.
- Both the peak [`start0`, `end0`) and the representative TSS interval [`rep_start0`, `rep_end0`) are zero-based and end-exclusive, in bp, on either strand. The latter comes from the BED thick interval. A one-base interval supplies a strand-specific `start_id` in the [transcript table](transcripts.tsv.gz) format. For 298 two-base intervals and one three-base interval that key stays blank. A key is a coordinate lookup, independent of any gene assignment.
- `positive_samples` counts columns with at least one tag in the 1,829-column human peak count matrix. `tags` sums raw counts over all columns. Replicates count separately. These values depend on library depth and sample composition. They cannot establish the number of cell types, a normalized expression rate or cell-specific use.
- The source associates transcripts with 120,058 peaks. It supplies gene identifiers for 99,881 peaks, including HGNC identifiers for 98,222. The 20,177 transcript-only peaks and 89,853 peaks lacking either assignment remain in the table. `tss_name` is the release label. `transcripts` and signed `distance_bp` preserve the source association, including ties and fractional distances. The [annotation notes](https://dbarchive.biosciencedbc.jp/data/fantom5/datafiles/reprocessed/hg38_v7/extra/CAGE_peaks_annotation/00README.txt.gz) describe proximity windows of 500 bp for Pol II transcripts and 50 bp for others. An assigned gene remains a candidate.
- `gene_sources`, `symbols`, `hgnc_ids`, `entrez_ids`, `uniprot_ids` and transcript IDs retain independent space-separated lists from the annotation. Never pair them by position. The [gene lookup](promoters-genes.tsv.gz) splits only the source's `Gene_source` field into 100,662 peak–identifier pairs. It indexes all 723 peaks with multiple identifiers (`n_sources` greater than one). Look up HGNC identifiers directly in [hgnc.tsv.gz](hgnc.tsv.gz). The 2 October 2018 annotations include GENCODE v28. They may differ from current symbols and accessions. No cross-release reassignment was made.
- The [excluded peaks](promoters-excluded.tsv.gz) preserve 339 problematic GRCh38 remappings and 168 dropped GRCh37 peaks separately. Dropped records have only their original `source_peak` and hg19 coordinates. They lack a reprocessed ID and annotation. Blank values throughout mean unavailable.

## Attribution and rebuild

**FANTOM5 © RIKEN licensed under CC Attribution 4.0 International**. The [LSDB Archive terms](https://dbarchive.biosciencedbc.jp/en/fantom5/lic.html) permit adaptation and redistribution with attribution under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). These tables select and join fields, summarize sample counts, split gene identifiers and add coordinate keys. See the [FANTOM5 atlas](https://doi.org/10.1038/nature13182), the [GRCh38 reprocessing study](https://pubmed.ncbi.nlm.nih.gov/28850105/) and the [peak definitions](https://dbarchive.biosciencedbc.jp/data/fantom5/datafiles/reprocessed/hg38_v7/extra/CAGE_peaks/00_readme.txt).

The [source manifest](promoters-sources.tsv) pins six compressed files from [FANTOM5 hg38_v7](https://dbarchive.biosciencedbc.jp/data/fantom5/datafiles/reprocessed/hg38_v7/extra/). The [Python 3.11+ builder](../../scripts/human_promoters.py) checks their SHA-256 digests, preserves the source BED order within each set and writes gzip files without timestamps or local paths.

```sh
source_dir=$(mktemp -d)
tail -n +2 docs/human-work/promoters-sources.tsv | cut -f3 | while read -r url
do
    curl -fsSL --retry 3 "$url" -o "$source_dir/${url##*/}" || exit 1
done
python3 scripts/human_promoters.py "$source_dir"
```
