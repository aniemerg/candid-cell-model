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
    'AACS': ('NM_023928.5', 77882, 18, 3256, 1.5, 1, 1, 'occupied', 1, 'parallel', 1),
    'AADAT': ('NM_016228.4', 29735, 13, 2250, 1.5, 2, 1, 'occupied', 1, 'parallel', 1),
    'AARS1': ('NM_001605.3', 37209, 21, 3437, 1.5, 1, 1, 'occupied', 1, 'parallel', 1),
    'AATF': ('NM_012138.4', 107918, 12, 2062, 1.5, 1, 1, 'occupied', 0.5, 'parallel', 1),
    'ABHD14B': ('NM_001146314.2', 5535, 4, 1657, 1.5, 1, 1, 'occupied', 1, 'parallel', 1),
    'ACADSB': ('NM_001609.4', 49285, 11, 5848, 1.5, 1, 1, 'occupied', 4, 'parallel', 1),
    'ACOT2': ('NM_006821.6', 6443, 3, 1622, 1.5, 1, 1, 'occupied', 1, 'parallel', 1),
    'ACP1': ('NM_004300.4', 13337, 6, 1474, 1.5, 1, 1, 'occupied', 0.5, 'parallel', 1),
    'ACSBG1': ('NM_015162.5', 67098, 14, 6215, 1.5, 1, 1, 'occupied', 1, 'parallel', 1),
    'ACSBG2': ('NM_030924.5', 57425, 15, 2734, 1.5, 2, 0.5, 'occupied', 0.5, 'parallel', 1),
    'ACSF3': ('NM_001243279.3', 62382, 11, 4095, 1.5, 1, 1, 'occupied', 1, 'parallel', 1),
    'ACSM3': ('NM_005622.4', 33568, 14, 2533, 1.5, 1, 1, 'occupied', 1, 'parallel', 1),
    'ACSM6': ('NM_207321.3', 34692, 11, 1675, 1.5, 1, 1, 'occupied', 1, 'parallel', 1),
    'ACTR3B': ('NM_020445.6', 95627, 12, 2213, 1.5, 2, 1, 'occupied', 1, 'parallel', 1),
    'ADAM18': ('NM_014237.3', 145498, 20, 2400, 1.5, 2, 1, 'occupied', 0.5, 'parallel', 1),
    'ADAM21': ('NM_003813.4', 7732, 2, 2647, 1.5, 2, 0.5, 'occupied', 1, 'parallel', 1),
    'ADAMTS16': ('NM_139056.4', 179975, 23, 4979, 1.5, 2, 0.5, 'occupied', 1, 'parallel', 1),
    'ADAMTS17': ('NM_139057.4', 370539, 22, 6329, 1.5, 2, 1, 'occupied', 1, 'parallel', 1),
    'ADAMTS20': ('NM_025003.5', 198338, 39, 6358, 1.5, 1, 1, 'occupied', 1, 'parallel', 1),
    'ADAMTS8': ('NM_007037.6', 23687, 9, 3628, 1.5, 1, 0.5, 'occupied', 0.5, 'parallel', 1),
    'ADAMTSL1': ('NM_001040272.6', 436798, 29, 7771, 1.5, 2, 1, 'occupied', 1, 'parallel', 1),
    'ADAMTSL2': ('NM_014694.4', 40816, 19, 3875, 1.5, 2, 0.5, 'occupied', 0.5, 'parallel', 1),
    'MATN2': ('NM_002380.5', 167661, 19, 4133, 1.5, 1, 1, 'occupied', 1, 'parallel', 1),
}

RNA_LOSS = {
    'AATF': 0.6931471805599453 / (6 * 11.12438),  # Median hours, S1 row 20
    'ACADSB': 0.6931471805599453 / (6 * 13.99092),  # Median hours, S1 row 74
    'ACP1': 0.6931471805599453 / (6 * 17.13829),  # Median hours, S1 row 97
}
