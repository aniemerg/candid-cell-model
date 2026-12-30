# RNA and protein under low oxygen

## Time course used for the expression response

[GSE186370](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE186370) and [associated study](https://pubmed.ncbi.nlm.nih.gov/35258521/). Control siRNA HeLa, DMEM with 10% FBS and 2 mM glutamine. Cells grown at 21% O₂ and moved to 1% O₂. Three samples per group, GSM5646557–59 baseline, GSM5646560–62 at 1 h and GSM5646563–65 at 24 h. The RNA counts use the column labels in the [featureCounts table](https://ftp.ncbi.nlm.nih.gov/geo/series/GSE186nnn/GSE186370/suppl/GSE186370_featurecounts.txt.gz). The table interleaves control and 24 h samples. Never assume the GEO matrix order. The A549 samples are excluded.

Run `python -m calibration.hela.hypoxia_extract /path/to/GSE186370_featurecounts.txt.gz 24` and then use argument 1 for the one-hour release. The two normalization files give SHA-256, group-specific size factors, and eligibility rules. Map only existing named genes via the Ensembl IDs of the earlier expression forecast. All 36 were resolved. Median ratios over positive counts within each six-library set place the libraries on comparable scales. This requires a relatively stable typical gene, with no direct evidence of global copies per cell. Omission ranges vary one replicate in each group and are not confidence intervals.

The 24 h responses set changes in effective RNA production in [the runnable program](../../../../runs/hela/hypoxia.py). The 1 h data were first processed after commit `0a71cd20c` fixed the time and protein contrasts. Same study and control libraries. No new validation of the 24 h expression levels.

## Selected protein challenge

[Bousquet et al.](https://doi.org/10.1155/2015/678527), [Table S1](https://pmc-oa-opendata.s3.amazonaws.com/PMC4572459.1/678527.f1.pdf), SHA-256 2cbc8d08ff90b35c2d88d0dc882986f434a445538d6ea7b837a89bfb68b1538b. HeLa P in high-glucose DMEM, 10% dialyzed serum for SILAC, 75 cm² flasks harvested at 72 h. Three independent replicates. Normalized protein ratio H/L, heavy 1% versus light 19% oxygen. Variability is the source statistic on log-transformed quantifications, not an SE on the raw ratio. Nominal gas percentages do not establish the oxygen concentration next to a growing monolayer.

`bousquet_s1.csv` transcribes every row in the published **regulated subset** matching an explicit model gene or UniProt identifier. The list selects on the outcome, which disadvantages a no-change baseline. It cannot estimate accuracy for the other proteins. Two printed SLC identifiers differ from the model accessions but match unique gene symbols. PKM2 corresponds to P14618, for which the model uses pooled PKM. Separate accession-only and conservative subsets are included. No unreported protein is assigned ratio one. If broader results from the same raw experiment are available, use those as the primary estimate of panel accuracy without treating this subset as independent.
