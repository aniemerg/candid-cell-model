# Find a Reactome event in the cell source

Search [event-files.tsv](event-files.tsv) for an exact `event_id` from the [human pathway work lists](topics.md). A row points to a literal citation in the published `human-work` snapshot `350f0b5c8a7219ca4ab31ee8848848b6e2409981`. A match may be a citation in a comment, an input table or a description of a neighboring process. Read the surrounding source to identify the actual mechanism and its owner.

```sh
python3 scripts/human_work.py event-files event_id=R-HSA-9023171 --limit 0
python3 scripts/human_work.py event-files path=runs/contributions/l03_mcee.py
```

For example, [the insulin granule contribution](../../runs/contributions/l01_ins_granule.py#L1) mentions `R-HSA-9023171` without a version. [The MCEE contribution](../../runs/contributions/l03_mcee.py#L1) cites version 4 of `R-HSA-71020`. These relative links follow the current checkout. For the frozen location append `github_path` to the repository's GitHub URL, separated by a slash. The `line` number is one-based.

| Status | How to use the reference |
| --- | --- |
| `unversioned` | The source gives the stable ID. Compare its context with the tabulated Reactome version. |
| `same_version` or `other_version` | The source gives a numeric suffix in `cited_version`. Check the event definition and any revision. |
| `no_lead` | No direct ID reference was found in scope. Look up [participant identities](reactome.md#trace-molecules), [candidate files by protein](owners.md), reaction IDs, aliases and shared stocks. A mechanism may already exist. |

The table includes each of the 13,515 distinct physiological topic IDs once per distinct path, line and cited version, or once with blank location fields. There are direct references for 2,949 IDs. Multiple branches, lines and files can all lead to one mechanism. This search cannot establish implementation, completeness or activity.

## Rebuild

Run `python3 scripts/human_event_files.py` or supply `--repository /path/to/checkout` containing the public snapshot. The [builder](../../scripts/human_event_files.py) reads committed Git objects only. It applies the topic selection to the snapshot's [Reactome 99 events](reactome.tsv.gz), keeping `scope=host` and `bridge=linked` with at least one listed root. It searches Python, TSV and CSV files under `runs/`, excluding sample, example, test, fixture, demo, benchmark, tutorial and set-aside contribution paths. Only explicit `R-HSA-` identifiers count. There is no propagation from branch names, parent events, molecular roles or imported modules.

Event identifiers and versions derive from the [Reactome Pathway Database](https://reactome.org/download-data), [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). The projection adds source locations and distinguishes versioned and unversioned citations.
