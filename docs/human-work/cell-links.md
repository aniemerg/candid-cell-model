# Start with a human cell type

Use the [cell index](cell-links.tsv) to choose a Cell Ontology ID. The 3,011 rows combine the [atlas and ontology](contexts.md), [developmental anatomy](development.md), [FANTOM5 libraries](cage-samples.md) and [ENCODE enhancer predictions](distal.md). Each source can contribute evidence even when another has no corresponding entry.

For example, the renal cortical epithelial cell, `CL:0002584`, has two primary-cell CAGE libraries and an ENCODE annotation. The atlas field says `unconfirmed` because no matching cell field was found in the selected atlas tables. It describes the scope of that atlas join only. Of 132 CL IDs with a selected CAGE library, 51 also appear in the atlas and 81 do not.

```sh
python3 scripts/human_work.py cell-links --contains label=renal
python3 scripts/human_work.py cell-links cl_id=CL:0002584
python3 scripts/human_work.py cell-targets cl_id=CL:0002584 status=tagged_peak
python3 scripts/human_gene.py GCK --cage CL:0000182
```

## Follow a B-cell example

1. Select `CL:0000236`. Its 11 libraries include two CD19-positive B-cell preparation labels.
2. Look up PAX5 in [cell-targets](cell-targets.tsv.gz). The ENCODE annotation has five distinct prediction keys for this gene. Four occur in both prediction methods. Both methods use some of the same experimental inputs.
3. The minus-strand start at chr9 position 37,034,267 (GRCh38, zero-based) coincides with the representative base of `hg_100719.1`. All 11 libraries have a tag in that peak. Five transcripts share the start. A second peak, `hg_100710.1`, overlaps another annotated start without an exact base match.
4. The [distal candidate](distal.md) overlapping `EH38E4495191` and the promoter-like element `EH38E4495202` are separate sites. A contributor could investigate whether the former affects initiation at the latter, which factors mediate the response and which message changes. The lookup establishes none of these steps.

```sh
python3 scripts/human_work.py cell-targets cl_id=CL:0000236 symbol=PAX5
python3 scripts/human_work.py distal cl_id=CL:0000236 gene_stable_id=ENSG00000196092
python3 scripts/human_gene.py PAX5 --cage CL:0000236
python3 scripts/human_work.py cell-peaks tss_id=hg_100719.1 --select tss_id,start_id,exact_ids,CL:0000236
```

## What the columns mean

**Cell links.** All matches require an exact CL identifier. There is no propagation from ancestors to more specific cell types. The [library selection](cage-samples.md) includes some ontology terms supplied by a sample's direct FF parent. No match based on a similar name was added. The three CL IDs shared by selected CAGE libraries and enhancer predictions are B cells, natural killer cells and renal cortical epithelial cells. Samples from different studies can differ in donor, preparation, age and state.

**Peak evidence.** Each of the 209,911 rows of [cell-peaks](cell-peaks.tsv.gz) reports the number of selected **libraries with at least one tag** under each of 132 CL and 110 UBERON terms. Find denominators and library IDs in [cell-peak-libraries](cell-peak-libraries.tsv). A library can occur in multiple columns. Avoid summing across terms. A count of zero describes this selection at the available read depth. An absent term has no column. Peak tags cannot resolve individual start bases or transcript identities. The paired `exact_ids` and `exact_symbols` lists retain all gene matches to the representative base, in the same order. Of 207,105 peaks with a positive column, 25,121 have an exact gene-start match. The [raw counts](cage-counts.md) also cover libraries with no CL or UBERON annotation.

**Predicted targets.** One row per ENCODE annotation and source gene ID summarizes 621,859 distinct keys as defined in the [prediction inventory](distal.md). `n_both` counts keys shared by both methods. The only join to GENCODE is by stable gene ID. The lookup makes no assignment of a predicted enhancer to a particular GENCODE start. The status column records the first applicable case below.

| Status | Rows | Meaning |
| --- | ---: | --- |
| unplaced_target | 561 | No current versioned locus for the target ID |
| no_exact_peak | 33,662 | No exact FANTOM5 representative base at an annotated start for this locus |
| no_matching_library | 40,571 | Exact peak exists but no selected library with this CL ID |
| zero_at_exact_peaks | 12,405 | All exact peaks have zero tags in all matching libraries |
| tagged_peak | 28,256 | At least one tag in a matching library at an exact peak |

These 115,455 rows include every source target in the six annotations. `exact_with_tags` lists the peaks in the final category. Contributors can investigate the missing links in any category.

## Sources and rebuild

These derived tables retain the source identifiers. See [CL and HRA](contexts.md), [anatomy](development.md), [GENCODE](genome.md), [FANTOM5](cage-counts.md) and [ENCODE](distal.md) for versioned inputs, transformations and attribution. FANTOM5 © RIKEN licensed under CC Attribution 4.0 International. Credit the ENCODE Project Consortium and the laboratories listed in [distal sources](distal.md).

After rebuilding the source tables, run these commands with Python 3.11 or newer.

```sh
python3 scripts/human_cell_links.py
python3 scripts/human_cell_peaks.py
python3 scripts/human_cell_targets.py
```
