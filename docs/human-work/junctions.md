# Human splice junctions and alternative exon paths

Use the [gene index](junctions.tsv.gz) to choose a locus. The [small summary](junctions-index.tsv) gives totals and the size of each group. The underlying [GENCODE 50 primary assembly annotation](https://www.gencodegenes.org/human/release_50.html) includes protein-coding and noncoding transcripts across biological contexts. This inventory describes annotated RNA structures. Neither the number of transcripts sharing a path nor a missing annotation measures a cell's splice choice.

**711,654 distinct junctions** connect successive exons within versioned loci. The 646,577 transcript paths include 617,543 multi-exon and 29,034 single-exon records. All joined to the matching transcript index. The 5,087,789 exon records contain 4,441,212 uses of a junction, counting repeats across transcripts.

The alternatives tables contain **400,550 local comparisons** with 1,410,463 observed options. Of 65,355 first-exon comparisons, 24,525 differ only at the outer boundary. Of 66,455 last-exon comparisons, 31,384 differ only there. Another 192,622 compare internal paths, including 137,298 with an annotated direct splice. The remaining 76,118 compare a direct splice with a continuous exon.

## Pick up a splice choice

For example, start with `DDX11L16` on chromosome 1. Its first exons entering the acceptor at boundary 12,009 have **11 different first-exon intervals but only three donor boundaries**. Compare `ENST00000832824.1` and `ENST00000832825.1`. Their first exons begin at different positions yet use the same first junction, `11211>12009`. Separate evidence for transcription initiation from evidence for splice-site selection.

```sh
python3 scripts/human_work.py junctions symbol=DDX11L16
python3 scripts/human_work.py junctions-choices-a 'choice_id=ENSG00000290825.2:first:>12009'
python3 scripts/human_work.py junctions-sites-a gene_id=ENSG00000290825.2 acceptor0=12009
python3 scripts/human_work.py junctions-paths-a transcript_id=ENST00000832824.1
```

The gene row gives the `shard` letter to use in each command. Filter by the full versioned `gene_id` to keep similarly named loci apart. Each transcript belongs to one shard.

| Shard | Reference sequences | Transcripts in exon order | Distinct junctions | Alternatives |
| --- | --- | --- | --- | --- |
| a | chr1–3 | [Paths](junctions-paths-a.tsv.gz) | [Sites](junctions-sites-a.tsv.gz) | [Choices](junctions-choices-a.tsv.gz) |
| b | chr4–8 | [Paths](junctions-paths-b.tsv.gz) | [Sites](junctions-sites-b.tsv.gz) | [Choices](junctions-choices-b.tsv.gz) |
| c | chr9–14 | [Paths](junctions-paths-c.tsv.gz) | [Sites](junctions-sites-c.tsv.gz) | [Choices](junctions-choices-c.tsv.gz) |
| d | chr15–22, X, Y, M and other primary sequences | [Paths](junctions-paths-d.tsv.gz) | [Sites](junctions-sites-d.tsv.gz) | [Choices](junctions-choices-d.tsv.gz) |

## Read a path

Coordinates are in base pairs on GRCh38.p14. Each exon is written `start0-end0` for the zero-based, half-open interval `[start0,end0)`. The `exon_ids` and `intervals` lists follow 5′ to 3′ [GENCODE exon numbering](https://www.gencodegenes.org/pages/data_format.html), including on the minus strand. Pipes separate list entries. Each `junctions` entry is the boundary pair connecting the corresponding exon to the next. These are positions **between bases**, without a sequence motif assignment.

| Strand | Donor boundary on upstream exon | Acceptor boundary on downstream exon |
| --- | --- | --- |
| + | `end0` | `start0` |
| − | `start0` | `end0` |

A site row groups one `donor0>acceptor0` pair within a single versioned locus and strand. `acceptors_at_donor` and `donors_at_acceptor` count the alternative partners including this pair. These counts expose splice branches even without a common terminal exon. The `first`, `internal` and `last` indicators show observed positions of this junction along annotated paths. A two-exon transcript has a junction that is both first and last. One pair can occur in several roles.

Use the exact `transcript_id` and `gene_id` in [transcripts.tsv.gz](transcripts.tsv.gz) to find the corresponding start or protein reference. A `single_exon` path has no splice junctions. Missing, duplicate or mismatched transcript joins, inconsistent parents, missing exons, incorrect numbering, incompatible outer coordinates and nonpositive gaps remain in the path table with a reason in `status` and no derived splice path. The source [mRNA_start_NF and mRNA_end_NF tags](https://www.gencodegenes.org/pages/tags.html) flag incomplete end evidence. Zero means that tag was absent.

## Compare alternatives

Each `choice_id` identifies a local comparison at one locus. Use `choice_id` plus `option` to pick up one alternative and `transcript_ids` to recover its exact annotated paths. Only groups with at least two observed options are emitted.

| Kind | Shared boundary or boundaries | Options |
| --- | --- | --- |
| first | Acceptor of the first junction | Distinct first-exon intervals |
| last | Donor of the last junction | Distinct last-exon intervals |
| internal | Donor before and acceptor after the internal segment | One internal exon per option, or an annotated direct junction across the segment. Where a direct junction exists, longer annotated exon paths are included in transcript order, separated by commas. |
| spanning | Both ends of an annotated junction | `direct` splice or a `continuous` exon extending strictly beyond both ends |

`outer_boundary_only` marks changes confined to the transcript end among terminal options. `splice_boundary` means at least one splice edge also differs. Gene-level `first_intervals` and `last_intervals` count all distinct terminal intervals of resolved multi-exon transcripts, including those without a common anchor. Choices can overlap. The local groups do not enumerate every pair of full transcript paths or establish regulated intron retention or mutually exclusive exons.

To extend a mechanism, identify the precursor, measured products, cell type and condition. Look for evidence that distinguishes the alternatives and distributes the same precursor among compatible products. Preserve the full transcript paths when linking multiple choices. Combining locally observed edges can otherwise create an unsupported transcript.

## Rebuild

Follow the [genome source instructions](genome.md#rebuild) to download the comprehensive primary assembly GTF and build the matching transcript table. Run `python3 scripts/human_junctions.py /path/to/gencode.v50.primary_assembly.annotation.gtf.gz`. The [builder](../../scripts/human_junctions.py) reads annotation only, checks the same pinned SHA-256 and preserves complete versioned identifiers, including suffixes. Data derive from [GENCODE](https://www.gencodegenes.org/pages/data_access), human release 50, Ensembl 116, GTF dated 8 April 2026. Alternate assemblies and separate prediction tracks fall outside this input.
