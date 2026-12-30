"""Conditional targets for post-inactivation RNA clearance.

Rows give RefSeq Select, mature length in nt, fraction at unit free DCP2,
assumed XRN1 nt/s, bound digestion stages and Luo et al. Table S2 row.
Gene matches in the stabilized column suggest a possible contribution.
They do not establish direct decapping, enzyme occupancy or an isoform
specific rate. Use only one representative message for each locus.

Luo et al., Biochemistry (2020), Table S2. The row numbers refer to the
original sheet. Here only identifiers and the indicated classification
are used. https://doi.org/10.1021/acs.biochem.0c00069.s001 (CC BY-NC 4.0)
https://creativecommons.org/licenses/by-nc/4.0/
UCSC hg38 ncbiRefSeqSelect, 13 August 2025, exon lengths summed without
a poly(A) tail. See runs.message_clearance for the kinetic assumptions.
"""

TARGETS = {
    'AACS': ('NM_023928.5', 3256, 0.25, 38, 2, 2),
    'ACSF2': ('NM_025149.6', 2177, 0.25, 46.5, 1, 8),
    'AFTPH': ('NM_203437.4', 4098, 0.25, 46.5, 1, 23),
    'AK4': ('NM_013410.4', 6845, 0.25, 38, 1, 29),
    'ALDH6A1': ('NM_005589.4', 5462, 0.25, 46.5, 1, 36),
    'ALKBH4': ('NM_017621.4', 2092, 0.25, 46.5, 1, 39),
    'ASB6': ('NM_017873.4', 4603, 0.25, 38, 1, 76),
    'ASF1B': ('NM_018154.3', 1689, 0.25, 46.5, 2, 78),
    'BAMBI': ('NM_012342.3', 1691, 0.5, 46.5, 1, 113),
    'CCDC12': ('NM_001277074.2', 841, 0.25, 46.5, 1, 195),
    'CHAMP1': ('NM_032436.4', 3799, 0.25, 46.5, 1, 254),
    'CHD9': ('NM_001308319.2', 11547, 0.25, 46.5, 1, 258),
    'CMIP': ('NM_198390.3', 4719, 0.25, 38, 1, 274),
    'CREBRF': ('NM_153607.3', 7778, 0.25, 46.5, 2, 296),
    'CSRNP2': ('NM_030809.3', 4517, 0.25, 38, 1, 305),
    'DAZAP2': ('NM_014764.4', 2064, 0.25, 46.5, 2, 325),
    'DBF4B': ('NM_145663.3', 3015, 0.25, 38, 1, 327),
    'DDX20': ('NM_007204.5', 3600, 0.25, 38, 1, 336),
    'DGCR2': ('NM_005137.3', 4438, 0.25, 46.5, 1, 343),
    'EAF1': ('NM_033083.7', 4447, 0.25, 38, 1, 378),
    'EGFL7': ('NM_016215.5', 1759, 0.25, 38, 2, 383),
    'ESF1': ('NM_001276380.2', 3188, 0.25, 38, 1, 413),
    'EYA3': ('NM_001990.4', 5999, 0.25, 46.5, 1, 419),
    'FAM174A': ('NM_198507.3', 1287, 0.25, 46.5, 1, 431),
    'FBXO28': ('NM_015176.4', 5427, 0.25, 46.5, 1, 451),
    'FBXO30': ('NM_032145.5', 9051, 0.25, 46.5, 1, 452),
    'FBXO42': ('NM_018994.3', 6227, 0.25, 46.5, 1, 455),
    'FIZ1': ('NM_032836.3', 2645, 0.25, 38, 1, 473),
    'FOXK2': ('NM_004514.4', 5243, 0.25, 38, 1, 489),
    'FOXRED2': ('NM_001102371.2', 4906, 0.25, 38, 1, 493),
    'GFPT2': ('NM_005110.4', 3034, 0.25, 38, 1, 523),
    'GINM1': ('NM_138785.5', 1943, 0.25, 38, 1, 526),
    'GINS3': ('NM_022770.4', 2200, 0.25, 38, 1, 527),
    'GPATCH1': ('NM_018025.3', 3191, 0.25, 46.5, 1, 546),
    'GRHL1': ('NM_198182.3', 3568, 0.25, 46.5, 1, 557),
    'HAUS1': ('NM_138443.4', 1072, 0.25, 38, 1, 571),
    'HAUS8': ('NM_033417.2', 1407, 0.25, 38, 1, 572),
    'ICE1': ('NM_015325.3', 7930, 0.25, 46.5, 1, 624),
    'IER2': ('NM_004907.3', 2110, 0.25, 46.5, 1, 630),
}
