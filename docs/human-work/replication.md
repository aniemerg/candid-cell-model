# Human DNA replication

Choose a GRCh38 interval and a named cell population. These public datasets distinguish three types of evidence. A candidate origin localizes a signal from short nascent strands. A broader initiation zone may contain several candidate origins. A timing profile describes when a region replicates, including DNA copied by a fork arriving from elsewhere.

| Evidence | Human contexts | Inventory |
| --- | --- | ---: |
| [SNS-seq candidate origins](replication-origins.tsv.gz) | 19-sample study with separate H9 stem cell, hematopoietic and primary mammary epithelial lists | 320,748 intervals |
| [Initiation zones](replication-zones.tsv.gz) | H1 embryonic stem cells | 3,141 zones |
| [Repli-seq timing](replication-timing.tsv.gz) | H1 and H9 embryonic stem cells and HCT116 as a tumor cell line comparator | 172,527 sample–bin profiles |

All intervals are in base pairs, zero-based, start-inclusive and end-exclusive. All three tables use the deposited hg38 assembly without lifting coordinates. The sources supply population measurements. A listed interval alone cannot establish a licensed site, a firing probability or a replication time for an individual cell.

## Follow a gene into S phase

The [start-to-timing lookup](timing-sites.tsv.gz) gives the containing 50 kb bin and its status for each of 390,364 [gene–start combinations](sites.md). Each of H1, H9 and HCT116 has bins containing 376,195 of these rows. The remaining 14,169 have no matching bin. An incomplete, missing or all-zero measurement inside a known bin retains that bin's ID and source status. There is no substitution from a neighboring region or another cell type.

```sh
python3 scripts/human_work.py timing-sites symbol=GCK
python3 scripts/human_work.py replication-timing timing_id=H9:chr7:44150000
```

GCK's two promoter examples both lie in the same timing bin. The interval cannot resolve which one was copied first. To rebuild, run `python3 scripts/human_timing_sites.py docs/human-work` after the [start join](sites.md) and the replication sources below.

## Pick up one interval

Candidate `HO_4142` spans chr1 [19251956, 19252393). It appears on the H9 and mammary epithelial lists. The overlapping H9 timing bin has its largest recorded signal in S2. An H1 initiation zone covers the same locus. Retain H1 and H9 as separate observations. A useful contribution could connect a replicated DNA interval to [chromatin state](elements.md), with an explicit distinction between initiation within the interval and arrival of a fork from a neighbor. Account for each DNA copy once.

```sh
python3 scripts/human_work.py replication-origins origin_id=HO_4142
python3 scripts/human_work.py replication-timing timing_id=H9:chr1:19250000
python3 scripts/human_work.py replication-zones zone_id=H1:chr1:19250000-19350000
python3 scripts/human_work.py replication-origins chrom=chr11 HC_SNS=listed pooled_class=core
```

## Candidate origins

[Akerman and colleagues](https://doi.org/10.1038/s41467-020-18527-0) supplied the `HO_` identifiers and candidate intervals on chromosomes 1–22, X and Y in [GSE128477](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE128477). Intervals range from 73 to 11,909 bp. They preserve peak boundaries, with no single-base start inferred. The pooled study includes untransformed and immortalized populations. `pooled_class` preserves the authors' signal-based classes, with 64,148 core and 256,600 stochastic candidates. Neither class supplies a per-cell firing rate.

| Column | Separate list | Listed |
| --- | --- | ---: |
| `H9_SNS` | H9 human embryonic stem cells | 74,534 |
| `HC_SNS` | Cord blood CD34-positive hematopoietic cells | 98,086 |
| `HMEC_SNS` | Primary human mammary epithelial cells | 37,703 |

The three lists overlap. In total 142,901 candidates occur on at least one, including 14,397 on all three. A blank means the authors did not list that candidate in this file. It leaves activity unresolved. `h9_timing_ids` links H9-listed autosomal intervals to every overlapping H9 timing window from a different study. Coordinate overlap does not establish identical culture conditions. The H9 file also contains 3,637 X and 15 Y calls. Keep these source records separate from any inference about chromosome copy state.

## Zones and timing

[Zhao and colleagues](https://doi.org/10.1186/s13059-020-01983-8) supplied [GSE137764](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE137764). The H1 BED contains 50–350 kb initiation zones at 50 kb resolution, covering 6,801 distinct windows. `source_row` is the one-based BED row. The timing table preserves both zone IDs on 15 shared windows. Only H1 has a zone file in this series. A missing zone ID for another sample says nothing about initiation there.

Each timing matrix covers the same 57,509 autosomal bins, nominally 50 kb with shorter terminal bins. `timing_id` combines sample, chromosome and start. S1 through S16 are ordered S-phase fractions in the deposited matrices. The fractions differ in sampling between the stem cell lines and HCT116. Keep them ordinal and separate from elapsed hours.

| Sample | Complete with positive signal | Partial | Missing | All zero |
| --- | ---: | ---: | ---: | ---: |
| H1 (WA01) | 55,114 | 35 | 2,355 | 5 |
| H9 (WA09) | 55,115 | 31 | 2,358 | 5 |
| HCT116 | 54,850 | 423 | 2,226 | 10 |

**The deposited scores do not sum to 100.** The [GEO sample description](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM4086851) describes percentages. The median sums among bins with 16 entries are 12.80, 9.03 and 9.06 respectively. The table retains the original numeric strings as smoothed scores without rescaling. `peak_fraction` reports only the largest entry in a complete profile with positive signal. Incomplete or all-zero vectors have no assigned peak. A timing maximum is insufficient to call an origin.

## Sources and rebuild

The [manifest](replication-sources.tsv) pins the nine processed GEO files by URL and SHA-256. The [Python 3.11+ builder](../../scripts/human_replication.py) consolidates published lists by ID, transposes timing matrices, labels missing data and links coordinate overlaps. The files need about 22 MB of source downloads. No sequence reads are required.

```sh
source_dir=$(mktemp -d)
tail -n +2 docs/human-work/replication-sources.tsv | cut -f3 | while read -r url
do
    curl -fsSL --retry 3 "$url" -o "$source_dir/${url##*/}" || exit 1
done
python3 scripts/human_replication.py "$source_dir"
```

Credit Akerman et al., Nature Communications (2020), and Zhao et al., Genome Biology (2020), with the GEO accessions above. Both articles are [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Zhao et al. also apply [CC0](https://creativecommons.org/publicdomain/zero/1.0/) to article data unless marked otherwise. The inventories adapt factual coordinates and scores from [public GEO deposits](https://www.ncbi.nlm.nih.gov/geo/info/download.html). [NCBI's policy](https://www.ncbi.nlm.nih.gov/home/about/policies/) addresses redistribution and possible third-party rights.
