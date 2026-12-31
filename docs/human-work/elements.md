# Candidate human cis-regulatory elements

[Browse counts by chromosome and class](elements-index.tsv) or [download the element table](elements.tsv.gz). This inventory preserves **2,348,854 distinct human accessions** in the ENCODE SCREEN Registry v4 across surveyed cells and tissues. It covers chromosomes 1–22, X and Y in GRCh38. All classes are included, even where no activity has been established in a particular cell.

Use the `element` accession as the pickup key. For example, select chr1 promoter-like candidates from the repository root.

```sh
gzip -dc docs/human-work/elements.tsv.gz |
    awk -F '\t' 'NR == 1 || ($3 == "chr1" && $7 == "PLS")'
```

Each row preserves the source interval and both identifiers. `element` is the EH38E accession. `anchor` is the fourth BED field, including both EH38D and EH38F identifiers. `assembly` is GRCh38. On `chrom`, `start0` is zero-based and inclusive and `end0` is exclusive, in base pairs. The registry does not provide a strand here. A one-base position `tss0` in [transcripts.tsv.gz](transcripts.tsv.gz) overlaps an interval on the same chromosome and assembly if `start0 <= tss0 < end0`.

| Source class | Elements | Registry annotation |
| --- | ---: | --- |
| PLS | 47,532 | Promoter-like |
| pELS | 249,464 | Proximal enhancer-like |
| dELS | 1,469,205 | Distal enhancer-like |
| CA-H3K4me3 | 79,246 | Accessibility and H3K4me3 |
| CA-CTCF | 126,034 | Accessibility and CTCF |
| CA-TF | 26,102 | Accessibility and transcription factor binding |
| CA | 245,985 | Accessibility only |
| TF | 105,286 | Transcription factor binding only |

[SCREEN classes](https://screen.wenglab.org/about) summarize signatures across biosamples. Signals contributing to a class may come from different cells. A class or coordinate overlap alone cannot establish a target, regulatory sign, exact binding site, factor identity, competition or activity in any particular cell. The reference inventory contains no target or activity assignments. For a proposed mechanism, retain the element ID, establish transcript identity and obtain independent evidence of the molecular partners, tissue, condition and effect. Keep missing evidence distinct from measured inactivity.

## Source and rebuild

The ENCODE Project Consortium and the Zhiping Weng laboratory at UMass produced the registry. Cite [Moore and colleagues, Nature (2026)](https://doi.org/10.1038/s41586-025-09909-9). See the [ENCODE data use policy](https://www.genome.gov/Pages/Research/ENCODE/ENCODE_Data_Use_Policy_for_External_Users_03-07-14.pdf) and [SCREEN downloads](https://screen.wenglab.org/downloads).

Download the six-field [Registry v4 GRCh38 BED](https://downloads.wenglab.org/Registry-V4/GRCh38-cCREs.bed). Run `python3 scripts/human_elements.py /path/to/GRCh38-cCREs.bed`. The [builder](../../scripts/human_elements.py) checks SHA-256 `a292aea64edea7efbef275140b78116efdef1bea5b729dc9e5513421dc868dda`, keeps BED order, labels the assembly, rearranges fields and writes the table and index. The ENCODE portal also hosts [ENCSR800VNX](https://www.encodeproject.org/annotations/ENCSR800VNX/) with [ENCFF420VPZ](https://www.encodeproject.org/files/ENCFF420VPZ/). Its BED9+ records have the same ordered chromosome, interval, cCRE accession and class values but omit the anchor column used here.
