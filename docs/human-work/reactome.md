# Human pathways, reactions and molecular forms

Pick a [branch](reactome-branches.tsv.gz), descend through [direct memberships](reactome-membership.tsv.gz) and use the [event ID](reactome.tsv.gz) as the contribution key. Cite its separate version and Reactome release 99. The inventory covers all 29 roots of the human hierarchy without a cell line, tissue or expression filter. It describes the starting evidence. Presence, activity and kinetic parameters in any particular cell remain open.

## Browse a branch

From the repository root, run the first command for all roots and their distinct reaction-like event counts. Each subsequent command shows a parent, one of its children or a participating molecular form. The commands read the committed tables offline.

```sh
python3 scripts/human_reactome.py
python3 scripts/human_reactome.py --children R-HSA-9612973
python3 scripts/human_reactome.py --children R-HSA-1632852
python3 scripts/human_reactome.py --children R-HSA-5672010
python3 scripts/human_reactome.py --children R-HSA-5675639
python3 scripts/human_reactome.py --children R-HSA-165662
```

For example, [R-HSA-5672010](https://reactome.org/content/detail/R-HSA-5672010) version 7 describes phosphorylation of ULK1 by active mTORC1. The same complex appears as an input and catalyst. Its MTOR active unit links to UniProt P42345. A contributor could connect that complex to the existing nutrient signal, account for ATP and ADP, and give the modified ULK1 form a downstream consumer. Check [the primary evidence](https://pubmed.ncbi.nlm.nih.gov/21258367/) and [the second study](https://pubmed.ncbi.nlm.nih.gov/21460621/) for organism, residue numbering and experimental context before transferring the rule.

Other entry points include `R-HSA-162582` for signaling, `R-HSA-1640170` for cell cycle, `R-HSA-73894` for DNA repair, `R-HSA-69306` for replication, `R-HSA-4839726` for chromatin and `R-HSA-74160` for transcription.

## Counting and provenance

The 19,235 distinct human IDs include 2,884 pathways and 19 cell lineage paths. These containers have 20,157 direct memberships. An event can have several parents. Deduplicate by ID across branches and count a common rule separately from its instances.

| Reaction-like class | IDs |
| --- | ---: |
| Reaction | 12,773 |
| BlackBoxEvent | 3,018 |
| FailedReaction | 457 |
| Polymerisation | 49 |
| CellDevelopmentStep | 29 |
| Depolymerisation | 6 |
| **Total** | **16,332** |

The [event table](reactome.tsv.gz) uses the release's `Event_2_species` link to Homo sapiens and the `R-HSA-` prefix. Pipe-separated fields retain multiple IDs. Blank cells indicate absent or withheld metadata. A missing measurement or citation conveys no zero effect.

- `root_ids` and `parent_ids` give all root and direct memberships. `source_rank` in the membership table is the zero-based source order within a parent. It does not establish execution order.
- `disease_branch` marks ancestry, independently of the direct disease annotation count and available Disease Ontology IDs. `normal_id` follows the explicit normal pathway or reaction link on 1,195 records. A normal event can also be used in a disease branch.
- `n_inferred_from` counts explicit source links. There are 2,513 human entries with such links. Keep them distinct from the optional `evidence_type` and event-level PubMed identifiers. An absent inference link cannot establish direct human measurement. The [317 multispecies evidence records](reactome-multispecies.tsv.gz) have human species links and `R-NUL-` identifiers. They sit outside the human event count.
- `scope=index_only` keeps keys, classification and membership while withholding names, participant links and reference detail. The script sets aside agent-specific and intervention contexts using dedicated branches, related species, linked molecular classes and conservative label matching. Some shared host biology may be masked. Check the scope before using totals.

## Trace molecules

`bridge=linked` covers 13,515 reaction-like events with at least one [molecular role](reactome-roles.tsv.gz). They have a route outside the disease and excluded branches, no direct disease annotation and no normal-counterpart pointer. Of these, 13,479 have both input and output rows and 5,846 have at least one catalyst form. The other reaction-like IDs comprise 844 `disease_context` and 1,973 `index_only` entries. Both groups have no molecular links here. Pathway entries use `container`.

1. Join `event_id` to the roles table. Keep repeated positions, including repeated copies of the same form. The source gives role order separately for each relation. Catalysts retain `active_unit_ids` when supplied. Regulatory classes and requirements remain distinct from substrates.
2. Join `form_id` to [48,739 physical forms](reactome-forms.tsv.gz). Retain the form, compartment and version when sharing stock. The direct links include 11,668 distinct UniProt accessions including isoforms and 1,859 ChEBI IDs. Match exact UniProt accessions to [human proteins](proteins.tsv.gz) where possible. Several forms can reference the same accession.
3. Follow [parts](reactome-parts.tsv.gz) from `form_id` to `part_id` recursively. A complex's `component` entries can be simultaneous. A set's `member` or `candidate` entries represent alternatives or uncertainty. A polymer's `repeat` identifies its unit without resolving length. Inspect chemistry and stoichiometry before assigning a flux. A black box may leave several steps unspecified.

## Account for inputs and outputs

The [stoichiometry table](reactome-stoichiometry.tsv.gz) groups the 13,515 linked events into 47,652 distinct event–form pairs. Use the two side counts to account for each immediate form once. `formal_delta` is output minus input per recorded event. Keep the original sides for reactant availability and catalyst identity, even for a form with zero net change.

| Basis on one side | Meaning | Form-side records |
| --- | --- | ---: |
| `implicit_one` | A single occurrence counts as one | 44,164 |
| `explicit_repeat` | The count is the number of separate source positions for the same form | 3,580 |
| `not_listed` | Other forms occur on this side, with zero entries for this form | 47,524 |
| `unresolved` | The entire side is absent. Its count and the net change stay blank | 36 |

`input_ranks` and `output_ranks` recover the corresponding positions in the roles table. Reactome's SQL stores these as ranked links. For example, in [R-HSA-10003645](https://reactome.org/content/detail/R-HSA-10003645) four ATP inputs and four ADP outputs also appear as coefficients of four in the [Reactome SBML export](https://reactome.org/ContentService/exporter/event/R-HSA-10003645.sbml). Across the release, 2,019 linked events have at least one repeated input or output. The 36 missing sides occur in black-box events.

```sh
python3 scripts/human_work.py reactome-stoichiometry event_id=R-HSA-10003645
python3 scripts/human_work.py reactome-stoichiometry event_id=R-HSA-5672010
python3 scripts/human_work.py reactome-assembly form_id=R-HSA-5675701
```

These are counts of the source's immediate forms. A set on the input side still needs a choice of member. A polymer can have variable length. A black box can combine several processes. A complete pair of sides establishes neither elemental balance nor an experimentally measured ratio. Check the chemistry before using a coefficient in a flux law.

The [assembly table](reactome-assembly.tsv.gz) groups complex components and polymer repeats by part, with raw `n_positions` and `source_ranks`. Only 21 complexes have an explicit true `stoichiometryKnown` flag. Their 37 distinct component links carry coefficients. Preserve the recorded positions for all others, but leave the coefficient unresolved if the flag is false or absent. A repeat position describes a unit. The [state table](reactome-states.tsv.gz) preserves minimum or maximum counts for 48 polymers. Alternative members and possible candidates stay in the parts table.

## Identify the molecular state

The additional form tables cover 48,709 forms. Thirty shared forms with direct disease annotations retain their original bridge rows only. Use `form_id` across all tables. A component and its containing complex can have different locations.

- The [state table](reactome-states.tsv.gz) carries the original reference identifiers and coordinates. Of 23,663 protein forms, 11,540 span positions 1 through the reference length, 10,680 cover a shorter segment, 1,390 have missing or nonpositive boundary or length data and 53 have inconsistent bounds. `protein_span` distinguishes these cases. A segment is a candidate processing product. Establish any cleavage mechanism and the fate of other fragments separately. The original negative coordinate values are left visible. Do not use them as offsets or treat a sequence coordinate as a genomic position.
- The [location table](reactome-locations.tsv.gz) retains each source `compartment`, a complex's `includedLocation` and any separate `goCellularComponent` assertion with GO identifiers. The last is a scalar and has no rank. Use the relation explicitly. Do not assign a parent's location to every constituent.
- The [names table](reactome-names.tsv.gz) preserves separate ranked labels and aliases on the same form. These are lookup terms. Molecular alternatives are separate forms linked by `member` or `candidate`. Alias ranks can have gaps because the context filter also screens individual names.
- The [modification table](reactome-modifications.tsv.gz) contains 16,785 annotations on 7,060 forms, including crosslinks and modified nucleotides. `n_modification_links` counts the original links, including 17 genetic replacements and four links to nonhuman references omitted here. Only 7,412 have a recorded coordinate. A missing coordinate leaves the site open. For 103 annotations the human reference differs from the form's reference (`matches_form_reference=0`). Verify alignment before transferring any position. Crosslink partner references and coordinates are separate lists. A `group_id` can be a source database identifier or a form already in the bridge. Some linked polymers and sets fall outside that scope and have only a `group_kind`.

For the ULK1 example, trace the output complex `R-HSA-5675701` through `R-HSA-5672130` to `R-HSA-5672131`. Its annotation places phosphoserine `MOD:00046` at coordinate 758 of UniProt O75385. The parent event counts one ATP input and one ADP output. The separate catalyst role adds no further copy.

```sh
python3 scripts/human_work.py reactome-states form_id=R-HSA-5672131
python3 scripts/human_work.py reactome-modifications form_id=R-HSA-5672131
python3 scripts/human_work.py reactome-locations form_id=R-HSA-5672131
```

## Rebuild

The [Python 3.11+ script](../../scripts/human_reactome.py) reads the [Reactome 99 SQL archive](https://reactome.org/download/99/databases/gk_current.sql.gz) as text. It verifies the release date of 2026-12-14 and SHA-256 `2d021f935c3d057ff9f5bca34897f0e6ecfc0b37161d189c30d262f84a9f615e`. It executes no SQL. Outputs have stable ordering and omit local filenames and timestamps from gzip headers.

```sh
source_dir=$(mktemp -d)
curl -fsSL https://reactome.org/download/99/databases/gk_current.sql.gz -o "$source_dir/gk_current.sql.gz"
python3 scripts/human_reactome.py --rebuild "$source_dir/gk_current.sql.gz"
```

Adapted from the [Reactome Pathway Database](https://reactome.org/download-data) under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). The tables select and join source records, normalize whitespace, separate context-only records and compute distinct branch counts. See the [Reactome data model glossary](https://download.reactome.org/documentation/DataModelGlossary_V90.pdf) for the underlying relations.
