# HeLa intracellular nucleotide pools

[`rost2020_hela_s3_nucleotide_pools.csv`](rost2020_hela_s3_nucleotide_pools.csv) preserves the five HeLa S3 biological replicates in Røst et al. 2020 Supplementary Table S2. All seven analytes have numeric values in each replicate. The paper cultured ATCC CCL-2.2 in high-glucose DMEM (D6429, nominally 25 mM glucose) with added glutamine, 10% FBS and antibiotics. Adherent cultures were sampled after two days at about 80% confluence. The authors quantified nucleotides by isotope-standard capillary ion chromatography tandem mass spectrometry, using separate dishes to measure cell counts and mean cell volume. The numbers describe extractable whole-cell pools. [Røst et al. 2020, §§3.1–3.5](https://doi.org/10.3390/metabo10020074), [D6429 medium formulation](https://www.sigmaaldrich.com/US/en/product/sigma/d6429)

| Analyte | Mean (µM) | Sample SD (µM) |
| --- | ---: | ---: |
| CTP | 314.4 | 54.9 |
| UTP | 679.4 | 125.6 |
| GTP | 478.0 | 84.0 |
| dATP | 13.26 | 2.14 |
| dCTP | 6.644 | 0.953 |
| dGTP | 3.646 | 0.763 |
| dTTP | 11.80 | 2.075 |

Choe et al. 2025 Data S1 reports adenylates in the `Metabolite concentrations` worksheet, including the baseline `This study` / `HeLa` row. The worksheet has no columns for these three ribonucleotides or four deoxyribonucleotides. [Choe et al. 2025](https://doi.org/10.1016/j.bpj.2025.03.037), [original Data S1 workbook](https://authors.library.caltech.edu/records/308tx-01374/files/1-s2.0-S0006349525002115-mmc2.xlsx?download=1)

## Independent amounts for comparison

[`hela_whole_cell_amount_comparisons.csv`](hela_whole_cell_amount_comparisons.csv) preserves approximate readings from two primary figures. Ceschin et al. used ATCC HeLa CCL-2, initially propagated in high glucose, then seeded in 5 mM glucose DMEM with 10% dialyzed FCS, 1 mM pyruvate, insulin, EGF and FGF-2. Figure 10 G, I and K give whole-cell extract amounts by liquid chromatography. The CSV uses only the 0 mM AICAr glucose control at day 2 after the initial 24 h attachment period. The medium supplements differ from the modeled baseline. The plotted bar heights represent means. [Ceschin et al. 2015, Methods and Fig. 10](https://doi.org/10.1074/jbc.M115.656017), [author repository PDF, p. 12](https://hal.science/hal-02354937v1/document#page=12)

Leeds et al. maintained ATCC HeLa in Eagle minimal essential medium with nonessential amino acids, 5% FBS and antibiotics. Figure 4 shows whole-cell dNTPs at different densities on 100 mm plates, spanning roughly 1.25 to 5.5 million cells per plate. Whole-cell pools were extracted and measured by a DNA-polymerase incorporation assay. The points combine three experiments. The CSV uses the filled symbols at the lowest and highest plotted densities, with values read from the axes. The assays and growth state help explain why these pool amounts span a broader range than the Røst estimates. [Leeds et al. 1985, Methods and Fig. 4](https://pmc.ncbi.nlm.nih.gov/articles/PMC369174/), [original p. 3446 scan](https://cdn.ncbi.nlm.nih.gov/pmc/blobs/aaed/369174/35c438df8cdb/molcellb00142-0124.png)

One `nmol/10^6 cells` equals one `fmol/cell`. One `pmol/10^6 cells` equals 0.001 `fmol/cell`. For Røst, convert concentration to amount using `fmol/cell = µM × cell_volume_pL / 1000` with the modeled whole-cell volume. A lumped pool can use these as initial amount anchors. Transfer to a cytosolic pool assumes comparable accessible fractions. The experiments report extractable amounts and do not resolve Mg-bound versus unbound nucleotide, organellar partition or individual cell-cycle states. Pool size alone supplies no synthesis or consumption flux.

## Rebuild

Extract `TableS2 Rost et al Jan2020.pdf` from the publisher’s supplement. Its SHA-256 is `171959f18803f0e64329fe8fc1d4f0eb7371bda47814caec16fb53cb43a1a2d9`. Run the following from the repository root with Poppler's `pdftotext` available. The script multiplies source M values by 10⁶ to obtain µM. [Røst supplementary archive](https://mdpi-res.com/d_attachment/metabolites/metabolites-10-00074/article_deploy/metabolites-10-00074-s001.zip)

```sh
python3 -B calibration/hela/human_gem/nucleotide_data/extract_rost.py \
  '/path/to/TableS2 Rost et al Jan2020.pdf'
```

For the amount comparisons, read the 0 mM bars in the Ceschin PDF on page 12 and the endpoint whole-cell markers in the Leeds scan on page 3446. Use their printed axes and retain approximate precision. The comparison table stores the original figure units and the converted fmol per cell.
