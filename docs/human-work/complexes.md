# Human complex assembly

Start with one of **2,518 curated human assemblies** in the [Complex Portal table](complexes.tsv.gz). Keep the `complex_id` and version together. The same table also indexes 15,282 computational candidates on a separate `predicted` track. Choose a cell type and location, identify the required molecular forms, and decide what happens to free subunits when the assembly forms, acts or dissociates.

| Track | Assemblies | Direct component groups | Evidence |
| --- | ---: | ---: | --- |
| `curated` | 2,518 | 10,145 | 1,146 have a physical interaction evidence code. The other 1,372 rely on reconstruction, including inference from related proteins or mixed-species experiments. |
| `predicted` | 15,282 | 79,118 | 14,965 hu.MAP and 317 MuSIC candidates. Copy counts and participant roles are unspecified throughout. |

The [component table](complexes-components.tsv.gz) includes 3,804 distinct protein identifiers on the curated track. The [GO links](complexes-go.tsv.gz) separate cellular components, molecular functions and biological processes. Only 555 curated complexes have an explicit identity reference to a complex in the local [Reactome forms](reactome-forms.tsv.gz). An absent reference leaves overlap open. Search by accession and assembly before adding a new stock.

## Pick up an assembly

For [CPX-503](https://www.ebi.ac.uk/complexportal/complex/CPX-503) version 1, the source records two copies each of MTOR, MLST8 and RPTOR. The human [cryo-EM study](https://pubmed.ncbi.nlm.nih.gov/27909983/) reports two such trimers. Reactome form `R-HSA-377400` lists those three components without specifying complex stoichiometry. Treat the sources as evidence for the same assembly. Link any proposed assembly rule to free subunit pools, keep the catalytic complex through a turnover, and identify evidence for compartment transfer or activation before connecting it to a signal.

```sh
python3 scripts/human_work.py complexes complex_id=CPX-503
python3 scripts/human_work.py complexes-components complex_id=CPX-503
python3 scripts/human_work.py reactome-assembly form_id=R-HSA-377400
python3 scripts/human_work.py complexes-components track=curated symbol=MTOR
python3 scripts/human_work.py complexes-go term=GO:0004674
```

## Read the components

- Each direct group combines equivalent participant entries with the same molecular identity and PSI-MI biological role in one assembly. `source_ranks` lists their one-based XML positions. `slot_counts` gives the corresponding copy counts in that order. Thus `1|1` contributes two copies. `n_slots` counts source entries and `n_components` counts groups. Neither necessarily counts molecules.
- Across curated groups, 6,643 have exact totals, 74 have ranges and 3,428 have unknown totals. `min_copies` and `max_copies` sum the stated bounds within a group. A range such as `0..1` preserves an explicit zero lower bound. A missing count appears as `?` and leaves both totals blank. Constraints between groups and assembly order remain open. Only 1,722 curated assemblies have exact counts for every direct group.
- `role_id` and `role` describe participation in this assembly. A specific role appears in 1,086 curated assemblies. `MI:0499` leaves it unspecified. A GO function belongs to the complex. It cannot identify the catalytic subunit by itself.
- For the 114 nested complex groups, follow `member_id` and `member_version` to the child assembly. Count either the intact child or its constituent stocks in the same balance. A `molecule set` refers to one choice of identity. Its [125 option links](complexes-options.tsv.gz) across 52 sets preserve candidate proteins separately. Never sum all options as required copies.
- Keep `member_id` with its `namespace` and `kind`. Protein isoform suffixes and processed-chain identifiers remain intact. All 329 processed-chain groups link by exact accession and feature ID to a [processing record](modifications.tsv.gz) via `feature_work_id`. `uniprot_parent` is a lookup into [reviewed proteins](proteins.tsv.gz). It cannot specify an active form.
- Protein symbols, HGNC IDs and versioned GENCODE gene IDs follow that parent through the [identity tables](functions.md). RNAcentral identifiers match the human suffix on HGNC RNA references. Preserve ambiguous lists independently. Do not pair values by position or assign the nearest gene. Of 9,507 curated protein groups, 9,497 have a gene link. A missing mapping retains the source participant.

## Scope and source

This is the [EMBL-EBI Complex Portal export of 20 November 2026](https://ftp.ebi.ac.uk/pub/databases/intact/complex/2026-11-20/). The builder uses PSI-MI XML 3.0 because it preserves participant roles, separate positions and count ranges. It selects the outer assembly in each file and checks its IntAct identity against the release manifest. For example, `CPX-26556` appears in the released human XML while absent from the corresponding ComplexTab file.

The source has 2,534 curated human XML records. Sixteen were set aside by a conservative context filter on names, participant origin and nested membership. Assemblies and biological participants require human taxon 9606. Taxon-independent ChEBI participants such as cofactors are retained, with unspecified antigen origin excluded. The inventory omits disease, intervention, sequence and experimental procedure text. GO links use only terms resolved in the local ontology after context filtering. Ordinary human assemblies can also have roles in other contexts. The tables establish no activity, copy number per cell, assembly kinetics or prevalence in healthy cells.

`eco` and `evidence` report the source assertion. `experimental_ids` retains explicit experimental cross-references. `model_ids`, `rhea` and `reactome_forms` use identity links only, with Reactome limited to complexes already in the human molecular bridge. See [Complex Portal 2025](https://doi.org/10.1093/nar/gkae1085) and [database licensing](https://www.ebi.ac.uk/complexportal/about#license_privacy). Complex Portal data are [CC0](https://creativecommons.org/publicdomain/zero/1.0/). The joined labels and cross-references also use [UniProt, HGNC and Gene Ontology](functions.md), [GENCODE](genome.md) and [Reactome](reactome.md). Retain their attribution and terms when reusing the tables.

## Rebuild

The [Python 3.11+ builder](../../scripts/human_complexes.py) pins the archive [SHA-256 values](https://ftp.ebi.ac.uk/pub/databases/intact/complex/2026-11-20/SHA256SUMS) and hashes of the uncompressed local tables. Start from the committed human work inventory. It reads the ZIP files in place and writes four deterministic gzip tables.

```sh
source_dir=$(mktemp -d)
base=https://ftp.ebi.ac.uk/pub/databases/intact/complex/2026-11-20
for path in released_complexes.txt psi30/human.zip psi30/human_predicted.zip
do
    curl -fsSL --retry 5 --retry-all-errors "$base/$path" -o "$source_dir/${path##*/}" || exit 1
done
python3 scripts/human_complexes.py "$source_dir"
```
