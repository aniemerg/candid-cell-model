# Human development

Pick a [stage](development-stages.tsv) and an [anatomical entity](development-anatomy.tsv). Trace the [cell references](development-cells.tsv), then look for human evidence in that structure at that stage. The stage inventory spans prenatal and postnatal development and aging. The anatomical inventory covers early development through Carnegie stage 20. Later structures and cell states need separate evidence.

For example, `EHDAA2:0000007` is the first arch artery. Its source records a start at Carnegie stage 09, an end at stage 13 and a developmental origin in `EHDAA2:0001118`. It belongs to the artery class `AEO:0000208`, which lists blood vessel endothelial cells (`CL:0000071`) as a part. A contributor could establish which endothelial state occurs there, when it appears and which molecular functions have direct support in that context.

```sh
python3 scripts/human_work.py development-anatomy anatomy_id=EHDAA2:0000007
python3 scripts/human_work.py development-cells anatomy_id=EHDAA2:0000007
python3 scripts/human_work.py development-markers comparison=different_id
```

## Stage and anatomy evidence

- The 239 HsapDv terms include 23 numbered Carnegie stages and five subdivisions of stages 05 and 06. `part_of`, `preceded_by` and `immediately_preceded_by` preserve the source hierarchy and order. Counts of anatomy starts, ends and markers refer to the exact stage ID. Counts do not include descendants.
- `start_dpf` and `end_dpf` are reference days after fertilization. `mpb` and `ypb` count months and years after birth. The first interval starts at zero and ends at one in the corresponding unit. `month_of_gestation` is a separate source annotation. These times describe a reference model. No times are interpolated or converted between clocks.
- The [historical human anatomy ontology EHDAA2](https://obofoundry.org/ontology/ehdaa2.html) is inactive. Its 2,456 non-obsolete terms include broad classes. Of these, 2,444 have a `starts_at` stage and 1,058 an `ends_at` stage. Blanks mean unspecified. A missing end gives no evidence of persistence. Same-stage starts and ends can occur. The inventory applies no duration rule.
- EHDAA2 contributes 2,958 direct `part_of` links and 2,125 `develops_from` links. Preserve multiple parents and distinguish location, class membership and developmental origin. The [93 referenced AEO and CARO classes](development-classes.tsv) use EHDAA2's own names. Lists use `|`, with identical repeated values shown once.
- Of [62 HsapDv marker assertions](development-markers.tsv), 49 point to EHDAA2. Nine use a different stage ID from the recorded anatomy start. Differences may reflect granularity or timing disagreements. For instance, somite 03 is a stage 09 marker with a stage 10 start. Preserve both when looking for evidence. The other markers use eight Uberon and five GO references. Follow `GO:0001843` for neural tube closure into the [GO inventory](functions.md). A process marker alone assigns no gene activity.

## Cell references

The [Cell Ontology human view](contexts.md) directly cross-references six EHDAA2 IDs (`cl_xref`). The other 1,178 rows (`class_has_part`) preserve two steps from EHDAA2, an entity's `is_a` link to a generic class and that class's `has_part` link to a cell. These are candidate associations. Neither route establishes cell presence or function at a particular stage.

Of those class paths, 1,087 match both a current context ID and its preferred label. In 53 the label changed and 38 point outside the human context inventory. The latter two groups retain the historical IDs with `cl_id` blank for resolution. `atlas_scope` describes atlas usage of the cell class alone. Avoid transferring adult expression or kinetics on the strength of this link.

## Sources and rebuild

The [builder](../../scripts/human_development.py) extracts identifiers, terms, relations and time annotations, joins the checked-in context tables and pins SHA-256 for each input. The following sources retain their respective licences.

- Bgee group, Uberon and EHDAA2 contributors, [Human Developmental Stages](https://obofoundry.org/ontology/hsapdv.html), [release v2025-01-23](https://github.com/obophenotype/developmental-stage-ontologies/releases/tag/v2025-01-23), OBO header dated 2021-02-05. [CC BY 3.0](https://creativecommons.org/licenses/by/3.0/).
- Jonathan Bard and contributors, [EHDAA2](https://github.com/obophenotype/human-developmental-anatomy-ontology/blob/b59f4faaed6d5d3c99dcdfb88eb1636c5817bd77/src/ontology/ehdaa2.obo), release 2024-01-11 with a 2014-05-26 edit date. See [Bard, Journal of Anatomy (2012)](https://doi.org/10.1111/j.1469-7580.2012.01566.x). [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/).
- [Cell Ontology contributors](https://github.com/obophenotype/cell-ontology/releases/tag/v2026-12-22), release 2026-12-22, [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). See the [context sources](contexts.md) for atlas attribution.

```sh
source_dir=$(mktemp -d)
org=https://github.com/obophenotype
curl -fsSL "$org/developmental-stage-ontologies/releases/download/v2025-01-23/hsapdv.obo" -o "$source_dir/hsapdv.obo"
curl -fsSL "https://raw.githubusercontent.com/obophenotype/human-developmental-anatomy-ontology/b59f4faaed6d5d3c99dcdfb88eb1636c5817bd77/src/ontology/ehdaa2.obo" -o "$source_dir/ehdaa2.obo"
curl -fsSL "$org/cell-ontology/releases/download/v2026-12-22/human-view.obo" -o "$source_dir/human-view.obo"
python3 scripts/human_development.py "$source_dir"
```
