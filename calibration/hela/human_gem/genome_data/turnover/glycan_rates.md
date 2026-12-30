# Glycan turnover provenance and independent alternatives

Evidence checked 2026-12-30. No parameters were fitted, no simulation was run, and the extracted source assignment table remains unchanged. All assay values below are **in vitro**; none is a measured HeLa active fraction.

## Why the repeated value is suspect

The pinned ecHumanGEM MAT contains enzyme coefficient `-95.7854 h`, which gives `1 / 95.7854 / 3600 = 2.9000012296e-6 s^-1`. The tiny deviation from `2.9e-6` is coefficient rounding, not a unit conversion introduced by our extractor. This value implies one catalytic event per enzyme every 95.8 hours under the source capacity convention.

Across all 28,890 extracted enzyme–reaction rows, exactly 12 have this value. They cover seven genes and seven base reactions:

| Source expanded reaction | Gene(s), one row each | Target reaction |
| --- | --- | --- |
| HMR_7266No1 | ALG1 | MAR07266 |
| HMR_7267No1 | ALG2 | MAR07267 |
| HMR_7268No1 | ALG2 | MAR07268 |
| HMR_7269No1 | ALG11 | MAR07269 |
| HMR_7270No1 | ALG11 | MAR07270 |
| HMR_7271No1 | DPM1, DPM2, DPM3 | MAR07271 |
| HMR_7271No2 | ALG12 | MAR07271 |
| HMR_7275No1 | DPM1, DPM2, DPM3 | MAR07275 |

The source repository's pinned [max_KCAT.txt](https://github.com/SysBioChalmers/ecModels/blob/d0e2ebf0c440e81f777b069fd52af037e006ea3d/ecHumanGEM/scripts/max_KCAT.txt#L2111) contains exactly one numeric `2.90E-06` row, at line 2111: EC **2.4.1.83**, GDP-mannose, **Cricetulus griseus**. This source was inspected remotely; the database file is not redistributed here. The exact numerical match and glycosyltransferase cluster strongly support shared borrowing from this DPM record. The MAT does not preserve matching tiers, so a particular fallback path cannot be proven retrospectively. [GECKO v2.0.2 matching code](https://github.com/SysBioChalmers/GECKO/blob/v2.0.2/geckomat/get_enzyme_data/matchKcats.m) permits nearest-organism matching and progressively broader EC wildcards. These individual assignments therefore cannot be described as independent human measurements, despite the publication's general description of human kinetic selection.

[BRENDA literature record 658867](https://www.brenda-enzymes.org/literature.php?e=2.4.1.83&r=658867) attributes the exact value to **Banerjee, Aponte and DaSilva 2004**, [DOI 10.1007/s10719-004-5538-2](https://doi.org/10.1007/s10719-004-5538-2), [PMID 15750789](https://pubmed.ncbi.nlm.nih.gov/15750789/). Its Table 3 reports wild-type CHO 10001 DPM apparent turnover of `2.3e-6 s^-1` without added Dol-P and `2.9e-6 s^-1` with Dol-P, assuming 32 kDa enzyme mass. This is the plausible originating experiment, rather than an ALG1, ALG2 or ALG11 assay. Full publisher text was inaccessible; the table was corroborated in the public follow-up below.

## The normalization problem

**Banerjee 2007**, *Cellular and Molecular Biology* 53(3):55–63, [article](https://cellmolbiol.org/index.php/CMB/article/view/1127), [primary PDF](https://cellmolbiol.org/index.php/CMB/article/download/1127/795/800), Table 1: wild-type Vmax `5.3 pmol/(mg ER-membrane protein min)` with Dol-P, `4.4` without. Table 2 repeats `2.9e-6` and `2.3e-6 s^-1`, assuming 32 kDa. Assay: 37 C, pH 7, GDP-Man up to 1 micromolar; two experiments. Bradford measured total membrane protein, not DPM catalytic sites.

The arithmetic reproduces the reported number:

`5.3e-12 mol/(mg min) * 1000 mg/g * 32000 g/mol / 60 = 2.827e-6 s^-1`.

Treating **all membrane protein as DPM** explains the number. With DPM mass fraction `f`, corresponding turnover would be approximately `2.83e-6/f s^-1`, before active-complex corrections. No `f` is measured here or selected. The mutant tables and prose also disagree on direction, precluding a regulatory multiplier without clarification.

## Direct human ALG2 kinetics

**Xiang et al. 2022**, [DOI 10.1038/s42003-022-03066-9](https://doi.org/10.1038/s42003-022-03066-9), [PMCID PMC8827073](https://pmc.ncbi.nlm.nih.gov/articles/PMC8827073/), Fig. 6c,d and Methods:

| Human ALG2 acceptor, converted to Man3GlcNAc2 | kcat, min^-1 | Converted s^-1 | Acceptor Km, micromolar |
| --- | ---: | ---: | ---: |
| Man2GlcNAc2, alpha1,3 intermediate | 5.4 +/- 0.7 | 0.090 +/- 0.01167 | 15.1 +/- 2.6 |
| Man2GlcNAc2, alpha1,6 intermediate | 63.2 +/- 7.8 | 1.0533 +/- 0.130 | 136.7 +/- 30.4 |

Mean +/- SD, three independent experiments; purified recombinant human His6-Trx-ALG2 from E. coli, phytanyl-linked acceptors, 2 mM GDP-Man, 5 ng/microliter enzyme, 37 C, 10 minutes. These apparent parameters use an artificial lipid. The first row matches **second-step** alpha1,6 addition in MAR07268: approximately 31,000 times the inherited value. It does not measure preceding MAR07267. The alternative intermediate is a minor route; its higher maximum should not replace the normal pathway rate. Preserve separate substrate limitation: assay GDP-Man exceeds physiological concentrations.

## Human DPM capacity without an intrinsic kcat

**Imbach et al. 2000**, [DOI 10.1172/JCI8691](https://doi.org/10.1172/JCI8691), reports **11.8 pmol/(min mg protein)** in healthy human skin fibroblast lysate and **0.7** in DPM1-deficient patient cells. The assay used 17 micromolar GDP-Man, added Dol-P, 37 C, pH 7.4 and measurements over 0–15 minutes. Cells were cultured in high-glucose DMEM/F12 plus 10% serum. This is a measured bulk capacity per total lysate protein; neither DPM abundance nor an uncertainty is supplied with that number.

A replaceable conversion is `kcat = 6.293e-6/f_DPM1 s^-1`, if 32 kDa is assumed and `f_DPM1` denotes active DPM1 mass divided by the assayed total protein. This equation exposes the missing abundance; it does not determine it. Alternatively, preserve the directly measured `11.8 pmol/(min mg protein)` as a clearly labeled fibroblast bulk-capacity comparison. It cannot be applied simultaneously with a separately counted live enzyme capacity without assigning a single owner.

**Maeda et al. 2000**, [DOI 10.1093/emboj/19.11.2475](https://doi.org/10.1093/emboj/19.11.2475), [PMCID PMC212771](https://pmc.ncbi.nlm.nih.gov/articles/PMC212771/), identifies human catalytic DPM1 and accessory DPM2/3. DPM2 raises activity about tenfold in a reconstitution/overexpression comparison, supporting a complex-dependent active fraction rather than three additive catalytic enzymes. It supplies no verified intrinsic turnover for transfer here.

## Other enzymes and reaction ownership

**Li et al. 2017**, [DOI 10.1016/j.bbagen.2016.09.023](https://doi.org/10.1016/j.bbagen.2016.09.023), Table 1, gives purified recombinant **yeast** His-Alg1 lacking its N-terminal membrane segment a specific activity of **6.25 micromol/(min mg enzyme)** on phytanyl-PP-GlcNAc2, with 2 mM GDP-Man at 30 C. This is not human ALG1 or a fitted saturated kcat. The authors report approximately 20,000-fold higher specific activity than crude yeast microsomes, independently illustrating why total membrane-protein normalization is unsuitable for per-enzyme capacity. No verified human ALG11/ALG12 absolute turnover was identified in this limited search.

Pinned reaction identities also warrant curation before changing a whole class numerically: MAR07271 produces Dol-P-Man and appropriately uses the DPM complex; MAR07275 consumes it to extend Man6 to Man7, yet contains a DPM1/2/3 GPR alternative. Likewise the old ALG12 alternative appears on the DPM-synthesis reaction. The extractor's exact-GPR check flags the changed ALG12 variant but cannot detect a biologically incorrect conjunction preserved across versions. The source glycan GPRs are therefore not validated by identifier/stoichiometry agreement.

The clearest evidence-based local change is a separately labeled **human ALG2 second-step** capacity. Using that rate for ALG1, ALG11, DPM or the first ALG2 step would remain a borrowed family estimate, requiring its own stated uncertainty. Retain the original ecHumanGEM values for provenance; do not interpret their shared low value as seven independently measured slow human enzymes. Correcting denominator or GPR problems should precede any global glycan multiplier.
