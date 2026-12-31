# Human cell types and states

Use a `cl_id` to identify a cell class. Add an `atlas_id` when a contribution depends on an anatomical site. For example, `CL:0000057` identifies fibroblasts. The atlas row `HRA2.6.blood-vasculature.37.CT1` places that class in the aorta (`UBERON:0000947`). A contributor can look for evidence on a specific process in human aortic fibroblasts and document the state, life stage and conditions under which it applies.

| Work list | Scope |
| --- | --- |
| [Atlas-linked classes](contexts.tsv) | 604 CL IDs. Of these, 557 occur as a terminal cell field and 47 only as broader classes in an atlas row. |
| [Unconfirmed classes](contexts-unconfirmed.tsv) | 2,407 more CL IDs in the human view. Establish normal human applicability and site independently. |
| [State labels](contexts-states.tsv) | 184 of the above IDs, including 31 with atlas links. |
| [Atlas fields](contexts-atlas.tsv.gz) | 11,732 individual cell fields, including 1,570 awaiting resolution. |
| [Table sources](contexts-sources.tsv) | 37 tables with authors, dates, versions and DOIs. |

## Scope and evidence

The [Cell Ontology release of 2026-12-22](https://github.com/obophenotype/cell-ontology/releases/tag/v2026-12-22) supplies 3,020 CL classes in its [human taxon view](https://github.com/obophenotype/cell-ontology/blob/v2026-12-22/src/ontology/cl.Makefile#L219-L254) for `NCBITaxon:9606`. We set aside the generic root `CL:0000000` and eight classes in the `is_a` branches for cells in vitro (`CL:0001034`) and abnormal cells (`CL:0001061`). This gives a working scope for normal human biology. Taxonomic compatibility alone leaves normal occurrence in humans open. Classes overlap, include broad categories and developmental stages, and can have multiple parents. The counts measure the inventory, never population sizes or a census of distinct cell types.

- `direct_taxon_9606` records an explicit `RO:0002162` link to human in the full CL release on 39 classes. Zero means no such direct line. Of the 39, 32 are in the unconfirmed list because they lack a matching atlas field.
- `is_a`, `develops_from` (`RO:0002202`) and `directly_develops_from` (`RO:0002207`) preserve immediate CL targets in the released human view. Lists use `|`. A parent may point to the excluded root.
- `state_words` indexes literal words in CL preferred labels, such as “cycling” and “quiescent”. The [script](../../scripts/human_contexts.py) lists the search vocabulary. Many states lack a distinct class or explicit label. For instance, activated skeletal muscle satellite cell `CL:0008016` has a `develops_from` link to quiescent `CL:0008012`. Both need human context evidence here. Check the ontology annotations and primary studies before assigning a transition, direction or rate.

## Resolving an atlas field

[Human Reference Atlas 2.6](https://humanatlas.io/release-notes/v2.6) supplies the [ASCT+B tables](https://humanatlas.io/asctb-tables). Each `atlas_id` preserves release, table slug, source row number and one-based cell field level. `position` distinguishes the last listed field in a row (`terminal`) from earlier fields (`ancestor`). `as_id` and `as_name` are the last anatomical field as supplied, with blanks preserved. Check the entire source row for anatomical qualifiers. `name` preserves the local cell name, which can differ in specificity from the ontology label.

Only an eligible `raw_id` with a matching `rdfs_label` gets a `cl_id`. Matches use the primary CL label (9,986 fields) or an EXACT synonym on that same ID (176), normalizing Unicode NFC, case and whitespace. `n_terminal` and `n_ancestor` count these fields across `atlas_tables`. The links establish usage in curated tables. They convey no cell abundance, gene activity, kinetics or independent replication.

Blank `cl_id` flags an open mapping. The `match` column distinguishes 584 PCL fields, 567 missing IDs, two invalid IDs, 16 obsolete IDs, 15 unrecognized CL IDs, two outside the human view, 44 missing labels and 340 label conflicts. For example, `HRA2.6.ureter.31.CT1` lists “pericyte” against `CL:0009112`, whose CL label is “centroblast”. Check the cited table before proposing a correction. Find open fields from the repository root with

```sh
gzip -dc docs/human-work/contexts-atlas.tsv.gz | awk -F '\t' 'NR == 1 || $2 == ""'
```

## Rebuild

The [standard-library script](../../scripts/human_contexts.py) pins SHA-256 for all three source files, preserves row identifiers and writes the atlas gzip without local filenames or timestamps. The output selects and joins fields from Cell Ontology contributors ([CC BY 4.0](https://creativecommons.org/licenses/by/4.0/)) and the [named atlas table authors](contexts-sources.tsv). The [HRA distribution terms](https://github.com/hubmapconsortium/hra-kg/blob/main/aws/README.md#license-and-citation) specify CC BY 4.0 by default with any exceptions in individual object metadata. Cite the table DOI when using its data.

```sh
source_dir=$(mktemp -d)
cl_release=https://github.com/obophenotype/cell-ontology/releases/download/v2026-12-22
for file in cl.obo human-view.obo; do
    curl -fsSL "$cl_release/$file" -o "$source_dir/$file"
done
atlas=hra-asctb-all.v2.6.json
curl -fsSL "https://human-reference-atlas.s3.us-east-2.amazonaws.com/releases/asctb-json/$atlas" -o "$source_dir/$atlas"
python3 scripts/human_contexts.py "$source_dir"
```
