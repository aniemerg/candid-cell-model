# From a molecule to its events

Start with a [reviewed protein](proteins.tsv.gz) or a ChEBI ID. Follow the [event participation table](reactome-participants.tsv.gz) into [Reactome forms and events](reactome.md). The same protein accession can occur on both sides of a reaction. For example, P01308 appears as proinsulin before and after disulfide formation. The peptide, redox state and compartment specify what has changed.

```sh
python3 scripts/human_work.py reactome-participants namespace=UniProt accession=P01308 event_id=R-HSA-264997
python3 scripts/human_work.py reactome-roles event_id=R-HSA-264997
python3 scripts/human_work.py reactome-forms form_id=R-HSA-264893
python3 scripts/human_work.py reactome-forms form_id=R-HSA-265075
python3 scripts/human_work.py owners-files accession=P01308
```

Of 13,515 events with participant records, 13,492 lead to an accession in these two namespaces through at least one of the following paths.

| Path type | Rows | Interpretation |
| --- | ---: | --- |
| direct | 28,292 | The form on the event carries the accession, or the source explicitly names an active unit carrying it. |
| component | 100,170 | The accession occurs within the form by one or more component links. |
| possible | 165,869 | At least one link along this route involves a set, candidate or other alternative. |

The index preserves the role, starting form and final form for each path type. Active units appear separately from the catalyst. The same accession may have several roles and paths in one event. This index omits repeated source ranks. Use the event records to recover stoichiometry. An alternative component does not make every member necessary or active.

Rebuild [the source tables](reactome.md) and then run `python3 scripts/human_participants.py`. Derived from [Reactome release 99](https://reactome.org/download-data), [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). This projection adds a reverse index and classifies paths without merging isoforms.
