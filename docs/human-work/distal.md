# Human enhancer–gene predictions

Pick a [primary-cell annotation](distal-sources.tsv), then a [prediction](distal.tsv.gz) by ENCODE file and one-based line. The source models supply the target gene. The [SCREEN v4 crosswalk](distal-elements.tsv.gz) separately identifies candidate regulatory elements covering part of the source interval. Gene proximity alone never assigns a target here.

For example, in [B cells](https://www.encodeproject.org/annotations/ENCSR195EYQ/), ENCODE-rE2G line 80029 of `ENCFF308MSM` and ABC line 70128 of `ENCFF014QGG` link `chr9:36993843-36994343` to PAX5 (`ENSG00000196092`). The 500 bp interval shares 342 bp with `EH38E4495191`. A contributor could establish which PAX5 start is used in that B-cell state and whether this particular registry element contributes to regulation. The two predictions share inputs and provide no independent replication.

```sh
python3 scripts/human_work.py distal cl_id=CL:0000236 interval=chr9:36993843-36994343
python3 scripts/human_work.py distal-elements element=EH38E4495191
python3 scripts/human_work.py distal-targets gene_stable_id=ENSG00000196092
```

## Source selection

The [manifest](distal-sources.tsv) pins twelve GRCh38 BED files released with ENCODE annotations on 2025-04-24. This panel covers primary [B cells](https://www.encodeproject.org/annotations/ENCSR195EYQ/), [natural killer cells](https://www.encodeproject.org/annotations/ENCSR481NBP/), [CD14-positive monocytes](https://www.encodeproject.org/annotations/ENCSR407QQL/), [lung microvascular endothelial cells](https://www.encodeproject.org/annotations/ENCSR596LGE/), [pulmonary artery endothelial cells](https://www.encodeproject.org/annotations/ENCSR959EGT/) and [renal cortical epithelial cells](https://www.encodeproject.org/annotations/ENCSR670TXW/). The cell label and CL ID agree between the annotation and input experiment. Input biosamples carry healthy or normal labels and no listed treatment or perturbation. Age category is unknown for the three non-blood samples. These metadata leave the precise physiological state unresolved.

The [file index](distal-index.tsv) reports two **prediction methods** per biosample. ENCODE-rE2G 1.0.0 combines accessibility, contact, ABC and genomic features. Activity-by-contact (ABC) 1.1.2 scores candidate activity and contact relative to other inputs to the gene. Both files use DNase-only configurations with shared accessibility data. Scores have method-specific scales. Neither supplies a measured regulatory sign, physical contact in that cell sample, expression effect or rate.

| Method | Source rows retained | Distinct keys within method | Rows overlapping a registry dELS |
| --- | ---: | ---: | ---: |
| ENCODE-rE2G | 377,699 | 377,670 | 264,190 |
| ABC | 467,992 | 467,961 | 310,240 |

- Both sources are already thresholded by ENCODE. The [builder](../../scripts/human_distal.py) excludes 240,094 promoter or self-promoter rows. All remaining genic and intergenic rows are included without additional score or distance thresholds. `min_score` is the smallest retained score in that file. This panel includes nearby candidates as well as distal ones. Absence from a file leaves the link unresolved.
- A comparison key comprises annotation, interval, Ensembl gene ID and source TSS. The union contains 621,859 keys, with 223,772 in both methods (`other_model=1`). Each file's `shared_keys` reports that intersection for its annotation. Sixty repeated within-file keys retain their own lines and point to the first via `first_line`. Line 1 is the header.
- `interval` uses GRCh38 zero-based, half-open BED coordinates in bp. `source_tss` preserves TargetGeneTSS as supplied. `source_distance` preserves distanceToTSS.Feature or ABC distance in bp. No start is assigned to a current transcript. [Target IDs](distal-targets.tsv.gz) link to [GENCODE 50](genome.md) by stable gene ID only. Of 20,524 targets, 97 lack an exact match. Pipe-separated source names preserve naming differences.
- The [registry crosswalk](elements.md) stores every positive intersection in bp, once per distinct interval and element. Of 293,728 intervals, 7,386 have none. `n_registry` counts all classes. `dels` lists just the distal enhancer-like accessions joined by pipes. Of 845,691 predictions, 573,973 overlap multiple registry elements. Even a unique overlap leaves the exact causal sequence and molecular partners unresolved.

## Rebuild and credit

Credit the [ENCODE Project Consortium](https://doi.org/10.1038/s41586-020-2493-4), John Stamatoyannopoulos's laboratory at the University of Washington for DNase-seq, and Jesse Engreitz's laboratory at Stanford for the linked predictions. Cite the [ENCODE accessions](distal-sources.tsv) and [Gschwind et al.](https://doi.org/10.1038/s41586-026-10781-4). See the [ENCODE data use policy](https://www.genome.gov/Funded-Programs-Projects/ENCODE-Project-ENCyclopedia-Of-DNA-Elements), [ENCODE-rE2G release](https://github.com/EngreitzLab/ENCODE_rE2G/releases/tag/v1.0.0), [ABC release](https://github.com/broadinstitute/ABC-Enhancer-Gene-Prediction/releases/tag/v1.1.2) and [SCREEN Registry v4 attribution](elements.md).

Run from the repository root with the checked-in elements and genes tables. The manifest records portal MD5 and SHA-256 of compressed files. The script verifies SHA-256. The twelve downloads total 58,275,684 bytes.

```sh
source_dir=$(mktemp -d)
tail -n +2 docs/human-work/distal-sources.tsv | cut -f1 | while read -r file; do
    curl -fsSL "https://www.encodeproject.org/files/$file/@@download/$file.bed.gz" -o "$source_dir/$file.bed.gz"
done
python3 scripts/human_distal.py "$source_dir"
```
