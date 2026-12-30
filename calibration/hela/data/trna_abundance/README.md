# HeLa cytosolic tRNA abundance scenarios

The four-pool values are **illustrative estimates** for ordinary HeLa, not measured absolute concentrations. The array and sequencing datasets disagree strongly. Neither measures aminoacylation or the fraction carrying queuosine. Keep those states separate.

## Array

Kirchner et al., *PLOS Biology* (2017), [doi:10.1371/journal.pbio.2000779](https://doi.org/10.1371/journal.pbio.2000779), Fig. 4C, S1 Data and S1 Text. The [source workbook](https://pmc-oa-opendata.s3.amazonaws.com/PMC5433685.1/pbio.2000779.s014.xlsx) has SHA-256 `4cf25e264d33020d8cd4dec703276414409d7d6663471181664245c7d3a93763`. HeLa ATCC CRM-CCL-2, cultured in DMEM or MEM with 10% FCS and 2 mM glutamine. Fig. 4C reports n = 3. The workbook sheet has six dye/concentration signals and ratios to the Val-GTA probe. The mean and SD are copied from its V and W columns. The source calls this an absolute concentration analysis, but the workbook's displayed ratios are relative to Val-GTA, not µM. The 41 probe means are divided by their sum (96.53366995) to create a **panel-normalized proxy**. Probe affinity, cross-hybridization and incomplete resolution of related families can distort this fraction. The authors describe 41 probes for 49 nuclear families and only 37 of 49 distinguishable by eight or more nucleotides. This is not a calibrated inventory of all cytosolic tRNAs. Source SD is not a biological confidence interval for our derived fraction.

The scenario assumes 30 million tRNAs per cell from an indirect HeLa RNA-composition estimate in [Jackson, Pombo and Iborra, FASEB J. (2000)](https://doi.org/10.1096/fasebj.14.2.242). The estimate uses roughly 3.5 million ribosomes per cell, RNA mass fractions and an assumed tRNA size. It is not a direct tRNA count. The assumed effective volume is 0.94 pL. Count = fraction × 30 million. Concentration in µM = count / (6.02214076e23 × 0.94e-12 L) × 1e6. A different cytosolic volume changes concentrations inversely. These estimates combine assay and volume assumptions and should be varied independently.

The source labels use DNA codons, which are converted to 5′–3′ RNA anticodons for the four G34 pools. Asn GUU, Asp GUC, His GUG and Tyr GUA have proxy fractions 4.1557%, 12.0461%, 0.4919% and 5.5494%, respectively. These are total family proxies and include molecules with different modification and charging states.

## Independent sequencing comparison

Forrest et al., *PLOS ONE* (2020), [doi:10.1371/journal.pone.0228730](https://doi.org/10.1371/journal.pone.0228730), [GSE138292 HeLa anticodon summary](https://ftp.ncbi.nlm.nih.gov/geo/series/GSE138nnn/GSE138292/suppl/GSE138292_HeLa_tRNA_anticodon_summary_RPM.csv.gz). SHA-256 `6ea329344ed3b4be74e4a5d049f1a71fe2d963945698e495d1bc412e23354024`. Source provides three HeLa RPM columns. The extraction excludes the unqualified Asn row, initiator Met and Sec, then divides each remaining anticodon RPM by the sum of the 47 retained rows in that replicate. Fractions are then averaged across replicates. This is a fraction of **retained mapped reads**, not a fraction of tRNA molecules. Mapping, reverse transcription and ligation biases can change between tRNAs. Source uses hg38 tRNA annotation and read mapping. Reported means are Asn-GTT 2.2301%, Asp-GTC 4.7668%, His-GTG 6.5192%, Tyr-GTA 0.03821%. Tyr-ATA is a separate 0.002277% read fraction and is excluded from the G34 proxy. No conversion of sequencing fractions to molecule numbers is supplied. The severe disagreement with the array, particularly His and Tyr, rules out treating either set as a precise absolute measurement.

## Files and reproduction

`kirchner_panel.csv` preserves the source means and SDs and the normalized proxy. `array_four_pool_scenario.csv` gives the explicit count and concentration assumptions. `forrest_hela_anticodons.csv` preserves source RPM and per-replicate and mean read fractions. Run `python3 -B extract_abundance.py --array SOURCE.xlsx --seq SOURCE.csv.gz --out OUTPUT_DIRECTORY` with openpyxl installed. Obtain the two source files from the links above.

## Turnover context

[Nwagwu and Nana (1980)](https://pubmed.ncbi.nlm.nih.gov/7400745/) estimated a roughly 50 h tRNA half-life in embryonic chick muscle from radiolabel turnover. This is a borrowed scale, not a HeLa measurement. A first-order rate at 50 h is ln(2)/50 = 0.0139 h⁻¹. Growth dilution is a separate contribution when amounts are expressed per cell. No HeLa isoacceptor-specific decay rates were established here.
