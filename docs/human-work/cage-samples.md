# FANTOM5 human CAGE libraries

The [library crosswalk](cage-samples.tsv) follows the source order of the [hg38_v7 human phase 1 and 2 peak matrix](promoters.md). All **1,829 libraries** have a unique `CNhs` identifier and match exactly one of 1,816 source sample records. The conservative selection retains **597 libraries from 590 samples** as candidates for studying baseline promoter use.

| Source category | `sample_class` | Libraries | Selected libraries | Selected samples |
| --- | --- | ---: | ---: | ---: |
| Primary cells | `primary_cell` | 564 | 418 | 416 |
| Tissues | `tissue` | 188 | 179 | 174 |
| Cell lines | `cell_line` | 271 | 0 | 0 |
| Time courses | `time_course` | 785 | 0 | 0 |
| Fractionations and perturbations | `fractionation_or_perturbation` | 21 | 0 | 0 |

```sh
python3 scripts/human_work.py cage-samples library_id=CNhs10837
python3 scripts/human_work.py cage-samples selected=1 ontology_ids=CL:0002544 --contains
python3 scripts/human_work.py cage-samples selected=1 sample_class=tissue ontology_ids=UBERON:0001013 --contains
```

For example, `CNhs10837` is an aortic endothelial library. Its source ID `11207-116A1` corresponds to `FF:11207-116A1`, with parent `FF:0000048` and cell type `CL:0002544`. Follow a library by `library_id`. Multiple libraries with the same `sample_id` refer to the same source sample. A sample may itself be pooled. A tissue signal cannot identify the producing cell on its own.

## Columns and evidence

* `column_index` indexes the complete original TSV row, with peak ID at index 0 and libraries at indices 1–1829. The builder extracts `library_id` and `sample_id` from that header, then matches the latter to Source Name in [HumanSamples2.0.sdrf.xlsx](https://dbarchive.biosciencedbc.jp/data/fantom5/datafiles/reprocessed/hg38_v7/basic/HumanSamples2.0.sdrf.xlsx). Category supplies the broad class. Species is human throughout.
* `selected=1` is a local screen for original tissue and primary-cell samples. After removing the three other categories (`outside_scope`), the builder screens the matrix title, source description and sample and parent ontology names. It excludes 126 libraries with context flags such as treatment, stimulation, controls, expansion, differentiation, disease or universal reference RNA (`context_excluded`). It also excludes 18 primary-cell libraries marked as mixtures or unclassifiable (`ambiguous_cell_type`) and 11 libraries with several specific FF parent groups (`multiple_groups`). The latter can include compatible annotations at different levels. Unmatched or incomplete sample records would remain `unknown`. No records in this release required that fallback.
* Of the selected libraries, 570 have a single specific FF parent (`eligible`) and 27 have only general groups (`eligible_broad_group`). The screen can miss unreported conditions or exclude useful samples. It provides no assurance of donor health, sample purity or an unaltered state in vivo. Cell culture, collection, sample composition and library depth can all affect the counts.
* `sample_label` comes from the source description after removing donor, pool and replicate suffixes. `ontology_ids` joins the FF sample ID, direct FF parents and explicit `derives_from` CL and UBERON IDs of the sample or specific parents with a vertical bar. General classes FF:0000002, FF:0000004, FF:0000210 and FF:0000998 contribute only their FF IDs. No additional ancestors or current ontology replacements were inferred. Sixteen selected libraries have only FF IDs. Unselected libraries retain the join keys, class and status only. A blank field carries no biological implication.

## Attribution and rebuild

**FANTOM5 © RIKEN licensed under CC Attribution 4.0 International**. See the [LSDB Archive terms](https://dbarchive.biosciencedbc.jp/en/fantom5/lic.html), [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/), [FANTOM5 promoter atlas](https://doi.org/10.1038/nature13182) and [FANTOM5 sample ontology](https://dbarchive.biosciencedbc.jp/en/fantom5/data-6.html). This adaptation selects and joins public sample fields, shortens labels, encodes classes, adds local selection statuses and projects direct ontology links from `ff-phase2-140729.obo.txt` in archive phase2.2.

The [manifest](cage-samples-sources.tsv) lists three sources and SHA-256 digests. The [builder](../../scripts/human_cage_samples.py) uses Python 3.11 or newer. The counts file is identical to the one in [the promoter manifest](promoters-sources.tsv). Reuse that download if available.

```sh
source_dir=$(mktemp -d)
tail -n +2 docs/human-work/cage-samples-sources.tsv | cut -f3 | while read -r url
do
    curl -fsSL --retry 3 "$url" -o "$source_dir/${url##*/}" || exit 1
done
python3 scripts/human_cage_samples.py "$source_dir"
```
