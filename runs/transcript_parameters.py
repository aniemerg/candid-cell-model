"""Gene-specific transcription kinetics and optional RNA turnover calibration.

UCSC Genome Browser, hg38 ncbiRefSeqSelect, 13 August 2025.
https://hgdownload.soe.ucsc.edu/goldenPath/hg38/database/ncbiRefSeqSelect.txt.gz
Use unique protein-coding entries whose translated length is consistent
with the reviewed human UniProtKB record. Introns contribute to transit
but are absent from the delivered RNA. These representative transcript
architectures do not establish isoform selection in a given tissue.

LOCI rows contain RefSeq accession, span in nucleotides, exon count,
exonic nt, assumed kb/min, lag stages, pause release per T, residual
processing mode and rate per T, export mode and passage rate per T.
Veloso et al., PMID 24714810, report a median near 1.5 kb/min in human
cells. Other velocities are sensitivity cases. The local mapping of
ten minutes per T is assumed. See runs.transcript_production.

RNA_LOSS uses selected gene-level half-lives from Tiana et al., RNA
26 (2020), 1006–1022, Supplementary Table S1, normoxic HUVEC columns
B, E, H. https://doi.org/10.1261/rna.072611.119 (CC BY-NC 4.0).
https://creativecommons.org/licenses/by-nc/4.0/
Source observations are transferred across cell types as assumptions.
Use the median of three independent pools, then convert hours to per-T
inactivation as ln(2) / (6 * median hours). This approximates disappearance
of active message. It does not measure deadenylation alone. Use the old
0.25/T inactivation when there is no suitable measurement or transfer.
The nominal drive scales with loss, preserving the reference amount in
a hypothetical unconstrained system. Actual transcription, processing
and export are limited and delayed.
"""

LOCI = {
    'A1BG': ('NM_130786.4', 8310, 8, 3382, 1.5, 1, 0.5, 'occupied', 1, 'parallel', 1),
    'AADAT': ('NM_016228.4', 29735, 13, 2250, 1.5, 2, 1, 'occupied', 1, 'parallel', 1),
}

RNA_LOSS = {
}
