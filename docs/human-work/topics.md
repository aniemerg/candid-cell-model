# Human pathway work lists

Choose a branch, then open its TSV on GitHub and search for a molecular action. The parent column shows one of its immediate pathways within that branch. An event in several branches appears once in each branch. Moving between branches does not create a different reaction. Names may be shared, so event ID and version keep the key. The first PMID is navigation only and is not an evidence claim. Reactome lists some features as inferred from another event. Those transfers are not direct observations of this event.

The linked events column counts the rows in the branch work list. The reaction-like events column counts all reaction-like events in the branch, including events not linked here. The work lists sit beside [the event hierarchy](reactome.md) and [the molecule index](participants.md), which cover the event table and participant detail.

| Branch | Name | Linked events | Reaction-like events | Work list |
| --- | --- | ---: | ---: | --- |
| R-HSA-9612973 | Autophagy | 117 | 117 | [R-HSA-9612973.tsv](topics/R-HSA-9612973.tsv) |
| R-HSA-1640170 | Cell Cycle | 469 | 474 | [R-HSA-1640170.tsv](topics/R-HSA-1640170.tsv) |
| R-HSA-1500931 | Cell-Cell communication | 206 | 208 | [R-HSA-1500931.tsv](topics/R-HSA-1500931.tsv) |
| R-HSA-8953897 | Cellular responses to stimuli | 599 | 613 | [R-HSA-8953897.tsv](topics/R-HSA-8953897.tsv) |
| R-HSA-4839726 | Chromatin organization | 144 | 150 | [R-HSA-4839726.tsv](topics/R-HSA-4839726.tsv) |
| R-HSA-9909396 | Circadian clock | 112 | 112 | [R-HSA-9909396.tsv](topics/R-HSA-9909396.tsv) |
| R-HSA-73894 | DNA Repair | 347 | 352 | [R-HSA-73894.tsv](topics/R-HSA-73894.tsv) |
| R-HSA-69306 | DNA Replication | 73 | 73 | [R-HSA-69306.tsv](topics/R-HSA-69306.tsv) |
| R-HSA-1266738 | Developmental Biology | 1012 | 1015 | [R-HSA-1266738.tsv](topics/R-HSA-1266738.tsv) |
| R-HSA-8963743 | Digestion and absorption | 28 | 30 | [R-HSA-8963743.tsv](topics/R-HSA-8963743.tsv) |
| R-HSA-1643685 | Disease | 45 | 2175 | [R-HSA-1643685.tsv](topics/R-HSA-1643685.tsv) |
| R-HSA-9748784 | Drug ADME | 2 | 126 | [R-HSA-9748784.tsv](topics/R-HSA-9748784.tsv) |
| R-HSA-1474244 | Extracellular matrix organization | 327 | 330 | [R-HSA-1474244.tsv](topics/R-HSA-1474244.tsv) |
| R-HSA-74160 | Gene expression (Transcription) | 1147 | 1150 | [R-HSA-74160.tsv](topics/R-HSA-74160.tsv) |
| R-HSA-109582 | Hemostasis | 338 | 367 | [R-HSA-109582.tsv](topics/R-HSA-109582.tsv) |
| R-HSA-168256 | Immune System | 1621 | 1947 | [R-HSA-168256.tsv](topics/R-HSA-168256.tsv) |
| R-HSA-1430728 | Metabolism | 2329 | 2380 | [R-HSA-1430728.tsv](topics/R-HSA-1430728.tsv) |
| R-HSA-8953854 | Metabolism of RNA | 245 | 246 | [R-HSA-8953854.tsv](topics/R-HSA-8953854.tsv) |
| R-HSA-392499 | Metabolism of proteins | 907 | 923 | [R-HSA-392499.tsv](topics/R-HSA-392499.tsv) |
| R-HSA-397014 | Muscle contraction | 35 | 53 | [R-HSA-397014.tsv](topics/R-HSA-397014.tsv) |
| R-HSA-112316 | Neuronal System | 211 | 221 | [R-HSA-112316.tsv](topics/R-HSA-112316.tsv) |
| R-HSA-1852241 | Organelle biogenesis and maintenance | 182 | 182 | [R-HSA-1852241.tsv](topics/R-HSA-1852241.tsv) |
| R-HSA-5357801 | Programmed Cell Death | 184 | 194 | [R-HSA-5357801.tsv](topics/R-HSA-5357801.tsv) |
| R-HSA-9609507 | Protein localization | 65 | 65 | [R-HSA-9609507.tsv](topics/R-HSA-9609507.tsv) |
| R-HSA-1474165 | Reproduction | 44 | 44 | [R-HSA-1474165.tsv](topics/R-HSA-1474165.tsv) |
| R-HSA-9709957 | Sensory Perception | 134 | 138 | [R-HSA-9709957.tsv](topics/R-HSA-9709957.tsv) |
| R-HSA-162582 | Signal Transduction | 2541 | 2641 | [R-HSA-162582.tsv](topics/R-HSA-162582.tsv) |
| R-HSA-382551 | Transport of small molecules | 438 | 463 | [R-HSA-382551.tsv](topics/R-HSA-382551.tsv) |
| R-HSA-5653656 | Vesicle-mediated transport | 247 | 254 | [R-HSA-5653656.tsv](topics/R-HSA-5653656.tsv) |

Derived from [Reactome release 99](https://reactome.org/download-data), [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Rebuild with `python3 scripts/human_topics.py` after updating the event tables.
