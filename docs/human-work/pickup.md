# What can I work on in parallel?

Pick one row below, or choose your own from the [pathway lists](topics.md), [molecular functions](go-index.tsv) or [other processes](phenomena.tsv). Each row identifies a specific extension outside the present five-project batch. It may build on an earlier contributor's mechanism. Check the [shared cell](../../runs/contributions/) for the molecule, reaction and synonyms first.

The current batch focuses on selected promoter inputs and accessibility, ten signal routes, commitment through division, fork and repair intermediates, and a few specialized examples including islet, hepatic, erythroid and rod physiology. The scope of the human model is broader. These work lists are public independently of the in-progress model code.

## Choose a connection

The event ID and version refer to [Reactome 99](reactome.md). The last column is a modeling question. The event is a starting reference and can describe only part of the proposed connection.

| Area | Starting point | What could another cell process read? |
| --- | --- | --- |
| Chromatin | [R-HSA-112429.4](https://reactome.org/content/detail/R-HSA-112429) · FACT | How many polymerases can traverse a nucleosome while FACT is already engaged elsewhere? |
| Chromatin | [R-HSA-5220952.4](https://reactome.org/content/detail/R-HSA-5220952) · TET | Which oxidized DNA bases become available to glycosylases and which remain marked after copying? |
| Chromatin | [R-HSA-4754187.2](https://reactome.org/content/detail/R-HSA-4754187) · KDM6 | Which histone substrates lose a repressive mark in a particular lineage, and what can bind after removal? |
| Transcription | [R-HSA-9012315.2](https://reactome.org/content/detail/R-HSA-9012315) · MYB | How does recruitment of P-TEFb change the rate of productive elongation from paused polymerase? |
| Transcription | [R-HSA-113414.3](https://reactome.org/content/detail/R-HSA-113414) · Pol II | When does an arrested polymerase recover or leave the template, and where does its partial transcript go? |
| RNA processing | [R-HSA-6803527.2](https://reactome.org/content/detail/R-HSA-6803527) · FGFR2 | How do ESRP1 and ESRP2 change the choice of receptor isoform and which signals the cell can receive? |
| Signaling | [R-HSA-4608825.5](https://reactome.org/content/detail/R-HSA-4608825) · planar polarity | How does the localized DVL pool affect polarity while other Wnt inputs draw on the same proteins? |
| Signaling | [R-HSA-1181149.5](https://reactome.org/content/detail/R-HSA-1181149) · activin | How much receptor is available for a second ligand and how is its signal removed? |
| Signaling | [R-HSA-169905.2](https://reactome.org/content/detail/R-HSA-169905) · neuronal TrkA | Which phosphorylated scaffold is available to recruit a downstream partner after receptor trafficking? |
| Cell cycle | [R-HSA-9686969.3](https://reactome.org/content/detail/R-HSA-9686969) · SKP2 | Can a change in SKP2 turnover alter the lifetime of CDK inhibitors and entry into S phase? |
| Cell cycle | [R-HSA-9624893.2](https://reactome.org/content/detail/R-HSA-9624893) · nuclear envelope | How does envelope reassembly limit the return of nuclear import in daughter cells? |
| Cell cycle | [R-HSA-77587.4](https://reactome.org/content/detail/R-HSA-77587) · histone RNA | How does export through shared pores affect histone supply during DNA replication? |
| Maintenance | [R-HSA-6781840.3](https://reactome.org/content/detail/R-HSA-6781840) · ERCC6 | How does a polymerase stalled on a lesion enter transcription-coupled repair and release an accessible template? |
| Maintenance | [R-HSA-110246.4](https://reactome.org/content/detail/R-HSA-110246) · MUTYH | How does an adenine paired with an oxidized guanine create a repair intermediate that shares downstream processing? |
| Maintenance | [R-HSA-5652009.3](https://reactome.org/content/detail/R-HSA-5652009) · PCNA | What fraction of clamps recruits a bypass polymerase, and how does ordinary replication resume? |
| Muscle | [R-HSA-390595.2](https://reactome.org/content/detail/R-HSA-390595) · troponin C | Which calcium pool pays for binding, and how does release limit force in a specified muscle type? |
| Sensory perception | [R-HSA-2454118.2](https://reactome.org/content/detail/R-HSA-2454118) · visual pigment | What limits return of the chromophore from the pigment epithelium to fully recovered rod opsin? |
| Circadian timing | [R-HSA-9983883.1](https://reactome.org/content/detail/R-HSA-9983883) · PER2 | Which phosphoforms move into the nucleus and which are cleared first in the chosen cell type? |

## Trace the molecules before writing a rule

For example, follow an event to its molecular forms and candidate source files. A search hit alone cannot establish that the cell already models this behavior.

```sh
python3 scripts/human_work.py reactome-roles event_id=R-HSA-6781840
python3 scripts/human_work.py reactome-participants event_id=R-HSA-6781840
python3 scripts/human_work.py proteins symbol=ERCC6
python3 scripts/human_work.py owners-files accession=Q03468
```

Use the event ID, context and intended change together to describe your contribution. Different cell types can share one reaction law. Keep separate inputs for conditions that alter its availability, partners or outcome.
