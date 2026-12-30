# Independent HeLa protein-abundance crosswalk

The independent HeLa panel contains **protein measurements in molecule ppm**. The [comparison](../../genome_proteins.py) uses 73 completely resolved protein groups to estimate a median conversion for diagnostic purposes. Model stocks still follow the original live expression cohorts. Uncertain candidates remain visible alongside the 2,859-gene crosswalk.

## Usable files

| File | Content |
| --- | --- |
| `mueller_human_gem.csv.gz` | All 2,859 Human-GEM genes; source values, missing observations, group ambiguity and baseline overlap remain explicit. |
| `mueller_additional_candidates.csv` | Seven baseline-unmatched candidates with exact ENSP mapping, a single primary protein group, one known reviewed gene in that group, and positive primary HeLa_new LFQ. |
| `mueller_overlap_controls.csv.gz` | **73 reference pairs** with fully resolved primary groups and exact baseline UniProt matches. Use these for a conservative normalization comparison. |
| `mueller_overlap_candidates.csv.gz` | 1,394 broader reference pairs. Their known reviewed accessions point to one gene, but some group accessions remain unannotated. |
| `mueller_summary.json` | Counts, source metadata and SHA-256 hashes of all six crosswalk inputs. |
| `crosswalk_mueller.py` | Standard-library-only data reconstruction; no cell-model imports. |

The seven additional candidates are CKM **35.2 ppm**, GAPDHS **88.4**, PGGHG **0.864**, PLA2G6 **4.98**, POLR1D **184**, GK2 **0.600** and PAPOLB **2.56**. All retain unreviewed/retired accessions that the local reviewed-protein annotation cannot resolve. They are **qualified candidates**, not fully resolved gene-specific absolute standards. The source group IDs and unmapped-accession counts are retained so later annotation can improve them. Do not allocate one shared group independently to several genes.

The initial exact-ENSP join finds 1,717 genes, including 85 without baseline accessions. The extra filters keep seven of those 85. The rejected 78 remain in the full table with reasons, rather than disappearing. For example, IDI2 shares a primary group with IDI1; PDHA2 with PDHA1; CPT1B with CPT1A. ELOVL6 has a PaxDB value but its primary HeLa_new LFQ is zero and HeLa_old is positive. Those are not clean new per-gene measurements. A zero LFQ entry or an absent PaxDB observation is not a biological zero.

## Sources, sample and processing

The quantitative source is **PaxDB v6.1**, dataset **1741115303**, [version-pinned HeLa abundance table](https://pax-db.org/downloads/6.1/datasets/9606/9606-PXD014877_Mueller_Nature_2020_Homo_sapiens_HeLa.txt), accessed 2026-12-30. It contains 9,635 rows. Its header identifies NSAF-based protein abundance, Q Exactive HF/DDA and the underlying study **Müller et al., Nature 2020**, [DOI 10.1038/s41586-020-2402-x](https://doi.org/10.1038/s41586-020-2402-x), [PXD014877](https://www.ebi.ac.uk/pride/archive/projects/PXD014877). This is an independent processing source from the five studies forming the existing 10,473-stock baseline.

PaxDB expresses abundance as **molecules of a protein per million protein molecules** in the sample, not mass ppm, RNA TPM, copies/cell, a catalytic active fraction or an instrument intensity. See [PaxDB unit definition](https://v6-0.pax-db.org/help). The dataset score 25.8 is an interaction-consistency score, not a per-protein precision or confidence interval. No per-protein uncertainty accompanies these values. No conversion to copies/cell has been chosen here.

The original [PRIDE metadata](https://www.ebi.ac.uk/pride/ws/archive/v2/projects/PXD014877) describes whole-proteome measurement with MaxQuant 1.6.1.13 and 1% peptide/protein FDR. The [deposition README](https://ftp.pride.ebi.ac.uk/pride/data/archive/2020/06/PXD014877/README.txt) lists eight new HeLa fractions named `20180920_QX3_JoMu_SA_LC12-7_uPAC200cm_HeLa+iRT_F1.raw` through `F8.raw`. Fractions are not independent biological replicates. [Supplementary Table 1](https://static-content.springer.com/esm/art%3A10.1038%2Fs41586-020-2402-x/MediaObjects/41586_2020_2402_MOESM2_ESM.xlsx), row 52, identifies human HeLa, ATCC CCL-2. This supports a distinct 2018 acquisition, rather than relabeling Nagaraj 2011, Wiśniewski 2012, Kulak 2014, Hein 2015 or Itzhak 2016. The metadata available here do not establish medium, cell volume, cell density, biological replicate spread or same-stock equivalence to our baseline. They do not fully specify which primary quantitative files/HeLa preparations the PaxDB table combines, so sample equivalence remains a limitation.

The orthogonal protein-group check uses the original [Supplementary Table 4](https://static-content.springer.com/esm/art%3A10.1038%2Fs41586-020-2402-x/MediaObjects/41586_2020_2402_MOESM5_ESM.csv), preserving row numbers and both HeLa_new and HeLa_old **LFQ intensities**. These intensities are used only for identity/presence checks. They are neither molar amounts nor copies. This table's presence check cannot establish that PaxDB used exactly the same aliquot. The local reviewed human annotation maps known source accessions to genes; unknown historical accessions are never silently treated as verified isoforms.

The baseline itself is a mass-normalized consensus from five studies. `baseline_input_copies` is its frozen model input; `baseline_raw_median_copies` is the median of its reported source copies. These are separate fields. `baseline_study_min_copies`/`max` describe existing normalized study variation, not uncertainty of the new PaxDB value. `baseline_studies` allows selection of better-supported references. No overlap-based scale is calculated in this data-only task.

## License and minimal derivative

PaxDB states **CC BY 4.0** for its database: [license](https://v5.pax-db.org/license), [v6 publication, DOI 10.1093/nar/gkaf1066](https://doi.org/10.1093/nar/gkaf1066). Attribute the PaxDB contributors and Müller et al. if reusing the numeric derivative. The original PRIDE project metadata declares **CC0**. The publisher article's copyright should not be conflated with the PRIDE deposition license. These files are a minimal transformation of source quantitative facts and accession groups, with identifier joins, filtering and source-row annotation. No raw spectra, peptide/protein sequences, full publisher supplement or external database dump is redistributed. Source URLs and input hashes permit reconstruction.

Human-GEM v2.2.0 annotations and the existing local accession mapping are reused with their upstream CC BY 4.0 attribution, detailed in the adjacent genes directory. Preserve existing baseline source attribution when redistributing the overlap columns.

## DPM2, NPC1L1 and conditional bounds

**DPM2 (ENSG00000136908, O94777) and NPC1L1 (ENSG00000015520, Q9UHC9) are not detected in this panel.** Their rows retain blanks, not invented copies or zeros. DPM1 and DPM3 are detected at 100 and 103 ppm; their existing frozen counts are approximately 391,287 and 110,634 chains/cell. Those numbers do not determine DPM2 abundance.

[Maeda et al. 2000](https://doi.org/10.1093/emboj/19.11.2475), Fig. 7, compares human DPM proteins expressed in DPM2-deficient CHO Lec15 cells. DPM1 stabilized by DPM3 remains catalytically active without DPM2. Activity per DPM1 is approximately tenfold higher with DPM2. The purification used human JY25 cells; neither experiment measures native HeLa copy numbers or a molar subunit stock ratio. DPM2 also participates in the GPI-GlcNAc transferase complex ([Watanabe et al. 2000](https://pmc.ncbi.nlm.nih.gov/articles/PMC302040/)), so its total stock need not equal DPM synthase complex abundance.

Under an explicitly **assumed** 1:1:1 ternary complex, its number cannot exceed `min(N_DPM1, N_DPM2, N_DPM3)`. The two measured stocks alone give a conditional upper bound of approximately 110,634 ternary complexes/cell; they give no positive lower bound on DPM2. The nonzero DPM1/DPM3 activity without DPM2 prevents converting observed DPM synthesis into an obligatory DPM2 copy bound without a regulatory model and an independently known basal turnover. Missing DPM2 is therefore an unknown allocation/assembly quantity, not measured evidence for zero catalytic capacity. No stoichiometric equality or copy estimate is installed here.

## Other candidates checked

OpenCell is **HEK293T**, not HeLa ([source context](https://opencell.sf.czbiohub.org/about)); its protein counts were not borrowed as HeLa observations. Bekker-Jensen 2017 and Morgenstern 2021 are already listed as transfer sources in the existing Dolgalev packet, so neither was presented as a new independent discovery. Independent PaxDB HeLa tables for Geiger 2012, Kocher 2014, Scheltema 2014 and McAfee 2016 were inspected but not added; they are smaller and require the same protein-group curation. The 2023 peptidisc membrane-enriched panel cannot supply whole-cell ppm without accounting for enrichment. Newer deep DIA intensity tables were not relabeled as absolute abundance.

## Reconstruct

Download the two quantitative files linked above to your own scratch directory; no archived worktree is executed. From this worktree root:

```sh
python3 -B calibration/hela/human_gem/genome_data/abundance/crosswalk_mueller.py \
  --genes /private/tmp/human-gem-hela.b6Cp5G/genes.tsv \
  --paxdb /private/tmp/hela-independent-abundance/9606-PXD014877_Mueller_Nature_2020_Homo_sapiens_HeLa.txt \
  --primary-groups /private/tmp/hela-independent-abundance/mueller2020-human-cell-lines.csv \
  --protein-gene-map data/human_proteins.tsv \
  --baseline-mapping calibration/hela/human_gem/genome_data/genes/mapping.csv \
  --baseline-abundance calibration/hela/frozen/abundance/copies.csv.gz \
  --output calibration/hela/human_gem/genome_data/abundance
```

Only this directory is written. The reconstruction performed here is a small serial table join, not a numerical model run. Compare its input hashes with `mueller_summary.json` to preserve the exact source release.
