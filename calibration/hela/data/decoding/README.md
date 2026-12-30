# HeLa decoding measurements

## Source and conditions

[Tuorto et al., EMBO Journal (2018)](https://doi.org/10.15252/embj.201899777), Fig. 3, provides a HeLa ribosome-footprint codon occupancy heatmap and a comparison of C-ending and U-ending codon decoding. The figure also includes SILAC protein codon-composition analysis, which measures a different endpoint. The source is available in [PMC](https://pmc.ncbi.nlm.nih.gov/articles/PMC6138434/) and [GEO GSE102315](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE102315).

The [codon occupancy table](https://ftp.ncbi.nlm.nih.gov/geo/series/GSE102nnn/GSE102315/suppl/GSE102315_CodonOccupancy.txt.gz) contains columns for two replicates per condition. The source labels are S, Sq, SF, SFqR and SFq. S denotes standard serum-containing medium and Sq adds 20 nM queuine. SF denotes serum-free medium for 45 days. SFq denotes serum-free medium with 20 nM queuine for 45 days. SFqR denotes 30 days serum-free followed by 15 days with 20 nM queuine. The source uses UltraCULTURE for serum-free culture. Standard HeLa medium was DMEM with 10% heat-inactivated FBS and 2 mM glutamine. The [combined footprint counts](https://ftp.ncbi.nlm.nih.gov/geo/series/GSE102nnn/GSE102315/suppl/GSE102315_combinedFootprintCounts.txt.gz) and [RNA-seq counts](https://ftp.ncbi.nlm.nih.gov/geo/series/GSE102nnn/GSE102315/suppl/GSE102315_combinedRNAseqCounts.txt.gz) are also deposited.

These are long-term culture conditions. They do not provide an acute queuine uptake or modification time course. The source records two footprint and two RNA samples per condition. Standard-medium serum may supply queuine independently of supplementation. Different media and prolonged culture can influence translation through mechanisms unrelated to tRNA modification.

## Measurement and normalization

The authors assigned an A site from footprint 5′ ends, using a +15 nt offset for 26–30 nt reads. They normalized A-site occupancy by the same codon's frequency in the non-decoded +1, +2 and +3 triplets, excluding the first 15 codons of each ORF. The table is a relative occupancy readout. A larger occupancy can imply longer dwell under comparable sampling and flux, but does not itself measure elapsed seconds. The ratio of C-ending to U-ending occupancies is a relative dwell proxy. An inverse ratio is a relative speed proxy under the additional assumption that occupancy scales with dwell time. Use matched synonymous pairs Asp GAC/GAU, Asn AAC/AAU, His CAC/CAU and Tyr UAC/UAU. Maintain replicate identity and report both directions of each ratio explicitly.

The paper's Fig. 3 compares C-ending with U-ending codons and describes standard errors from permuted occupancy ratios. Replicate variation in a deposited table does not reproduce the paper's permutation uncertainty. Ribosome footprint density can reflect initiation, ribosome traffic, sequence context, footprint processing and selection. A normalized codon occupancy is not an absolute whole-cell translation flux or an isolated biochemical rate. The SILAC codon-composition panel concerns the composition of proteins with changed abundance and also reflects degradation.

## Data handling

The source table is projected by condition after the corresponding model forecasts are frozen.

## Primary comparison release

`primary.csv` contains the 61 sense codons in RNA notation and only the SF and SFq footprint occupancy columns. The original numbers are preserved as text. The other condition columns are deliberately excluded. The source values are positive normalized occupancies. They are not signed effect sizes or absolute dwell times.

Run the following command to project the authorized columns without storing the full source table.

```sh
curl --fail --silent --show-error -L 'https://ftp.ncbi.nlm.nih.gov/geo/series/GSE102nnn/GSE102315/suppl/GSE102315_CodonOccupancy.txt.gz' | gzip -dc | python3 -B extract_primary.py - primary.csv
```

The extractor omits stop codons and converts DNA T to RNA U if necessary. SF and SFq compare the same serum-free medium without and with 20 nM queuine over 45 days. Use the two source replicates separately. The rescue and serum conditions are stored separately for later comparisons.

## Rescue and serum diagnostic releases

`rescue.csv` contains only SFqR replicates. `serum.csv` contains S and Sq replicates. Both retain all 61 sense codons and source occupancy units. Compare rescue to the separately stored SF and SFq data in `primary.csv`. Serum-containing comparisons are a separate diagnostic because serum can supply queuine and changes other culture conditions.

```sh
curl --fail --silent --show-error -L 'https://ftp.ncbi.nlm.nih.gov/geo/series/GSE102nnn/GSE102315/suppl/GSE102315_CodonOccupancy.txt.gz' | gzip -dc | python3 -B extract_secondary.py - rescue.csv serum.csv
```
