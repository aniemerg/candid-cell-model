"""Gene-specific transcription kinetics and optional RNA turnover calibration.

UCSC Genome Browser, hg38 ncbiRefSeqSelect, 13 August 2025.
https://hgdownload.soe.ucsc.edu/goldenPath/hg38/database/ncbiRefSeqSelect.txt.gz
Use unique protein-coding entries whose translated length is consistent
with the reviewed human UniProtKB record. Introns contribute to transit
but are absent from the delivered RNA. These representative transcript
architectures do not establish isoform selection in a given tissue.

LOCI rows contain RefSeq accession, span in nucleotides, exon count,
exonic nt, assumed kb/min, lag stages, pause release per T, residual
processing mode and rate per T, export mode, passage rate per T and
the terminal exon length used for overlapping splicing (nt). Zero
means use only residual processing, regardless of exon length.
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
    'A1BG': ('NM_130786.4', 8310, 8, 3382, 1.5, 1, 0.5, 'occupied', 1, 'parallel', 1, 0),
    'AACS': ('NM_023928.5', 77882, 18, 3256, 1.5, 1, 1, 'occupied', 1, 'parallel', 1, 0),
    'AADAT': ('NM_016228.4', 29735, 13, 2250, 1.5, 2, 1, 'occupied', 1, 'parallel', 1, 0),
    'AAGAB': ('NM_024666.5', 53995, 10, 3132, 1.5, 1, 1, 'occupied', 2, 'parallel', 1, 0),
    'AARS1': ('NM_001605.3', 37209, 21, 3437, 1.5, 1, 1, 'occupied', 1, 'parallel', 1, 0),
    'AARS2': ('NM_020745.4', 14617, 22, 4798, 1.5, 2, 2, 'occupied', 1, 'parallel', 1, 0),
    'AASDHPPT': ('NM_015423.3', 21034, 6, 2767, 1.5, 1, 1, 'occupied', 2, 'parallel', 1, 0),
    'AATF': ('NM_012138.4', 107918, 12, 2062, 1.5, 1, 1, 'occupied', 0.5, 'parallel', 1, 0),
    'ABCA7': ('NM_019112.4', 25466, 47, 6815, 1.5, 1, 1, 'occupied', 1, 'parallel', 1, 0),
    'ABCA9': ('NM_080283.4', 86440, 39, 6377, 1.5, 1, 1, 'occupied', 2, 'parallel', 1, 0),
    'ABHD14B': ('NM_001146314.2', 5535, 4, 1657, 1.5, 1, 1, 'occupied', 1, 'parallel', 1, 0),
    'ACAA2': ('NM_006111.3', 31370, 10, 2926, 1.5, 2, 1, 'occupied', 1, 'parallel', 1, 0),
    'ACAD10': ('NM_025247.6', 71047, 21, 4006, 1.5, 1, 1, 'occupied', 1, 'parallel', 1, 0),
    'ACADSB': ('NM_001609.4', 49285, 11, 5848, 1.5, 1, 1, 'occupied', 4, 'parallel', 1, 0),
    'ACOT1': ('NM_001037161.2', 6654, 3, 1686, 1.5, 1, 1, 'occupied', 1, 'parallel', 1, 0),
    'ACOT13': ('NM_018473.4', 37970, 3, 4041, 1.5, 2, 1, 'occupied', 2, 'parallel', 1, 0),
    'ACOT2': ('NM_006821.6', 6443, 3, 1622, 1.5, 1, 1, 'occupied', 1, 'parallel', 1, 0),
    'ACP1': ('NM_004300.4', 13337, 6, 1474, 1.5, 1, 1, 'occupied', 0.5, 'parallel', 1, 0),
    'ACP5': ('NM_001611.5', 2986, 5, 1381, 1.5, 1, 1, 'occupied', 1, 'parallel', 1, 0),
    'ACSBG1': ('NM_015162.5', 67098, 14, 6215, 1.5, 1, 1, 'occupied', 1, 'parallel', 1, 0),
    'ACSBG2': ('NM_030924.5', 57425, 15, 2734, 1.5, 2, 0.5, 'occupied', 0.5, 'parallel', 1, 0),
    'ACSF2': ('NM_025149.6', 48620, 16, 2177, 1.5, 2, 1, 'occupied', 1, 'parallel', 1, 0),
    'ACSF3': ('NM_001243279.3', 62382, 11, 4095, 1.5, 1, 1, 'occupied', 1, 'parallel', 1, 0),
    'ACSL3': ('NM_004457.5', 83604, 17, 5577, 1.5, 1, 1, 'occupied', 1, 'parallel', 1, 0),
    'ACSM3': ('NM_005622.4', 33568, 14, 2533, 1.5, 1, 1, 'occupied', 1, 'parallel', 1, 0),
    'ACSM6': ('NM_207321.3', 34692, 11, 1675, 1.5, 1, 1, 'occupied', 1, 'parallel', 1, 0),
    'ACSS3': ('NM_024560.4', 183132, 16, 8391, 1.5, 2, 1, 'rapid', 4, 'parallel', 1, 0),
    'ACTR2': ('NM_005722.4', 43423, 9, 3783, 1.5, 1, 1, 'occupied', 4, 'parallel', 1, 0),
    'ACTR3B': ('NM_020445.6', 95627, 12, 2213, 1.5, 2, 1, 'occupied', 1, 'parallel', 1, 0),
    'ACTR5': ('NM_024855.4', 24061, 9, 2547, 1.5, 2, 1, 'occupied', 1, 'parallel', 1, 0),
    'ACTR6': ('NM_022496.5', 23610, 11, 1737, 1.5, 2, 1, 'occupied', 0.5, 'parallel', 1, 0),
    'ADAM18': ('NM_014237.3', 145498, 20, 2400, 1.5, 2, 1, 'occupied', 0.5, 'parallel', 1, 0),
    'ADAM21': ('NM_003813.4', 7732, 2, 2647, 1.5, 2, 0.5, 'occupied', 1, 'parallel', 1, 0),
    'ADAMTS16': ('NM_139056.4', 179975, 23, 4979, 1.5, 2, 0.5, 'occupied', 1, 'parallel', 1, 0),
    'ADAMTS17': ('NM_139057.4', 370539, 22, 6329, 1.5, 2, 1, 'occupied', 1, 'parallel', 1, 0),
    'ADAMTS18': ('NM_199355.4', 152907, 23, 5833, 1.5, 2, 1, 'occupied', 0.5, 'parallel', 1, 0),
    'ADAMTS19': ('NM_133638.6', 278386, 23, 5201, 1.5, 2, 1, 'occupied', 1, 'parallel', 1, 0),
    'ADAMTS20': ('NM_025003.5', 198338, 39, 6358, 1.5, 1, 1, 'occupied', 1, 'parallel', 1, 0),
    'ADAMTS6': ('NM_197941.4', 333183, 25, 7309, 1.5, 2, 1, 'occupied', 1, 'parallel', 1, 0),
    'ADAMTS8': ('NM_007037.6', 23687, 9, 3628, 1.5, 1, 0.5, 'occupied', 0.5, 'parallel', 1, 0),
    'ADAMTSL1': ('NM_001040272.6', 436798, 29, 7771, 1.5, 2, 1, 'occupied', 1, 'parallel', 1, 0),
    'ADAMTSL2': ('NM_014694.4', 40816, 19, 3875, 1.5, 2, 0.5, 'occupied', 0.5, 'parallel', 1, 0),
    'ADAMTSL3': ('NM_207517.3', 385720, 30, 7299, 1.5, 1, 1, 'occupied', 4, 'parallel', 1, 0),
    'ADAT1': ('NM_001324445.2', 26414, 10, 5757, 1.5, 1, 1, 'occupied', 1, 'parallel', 1, 0),
    'ADGRA2': ('NM_032777.10', 48014, 19, 6944, 1.5, 1, 1, 'occupied', 4, 'parallel', 1, 0),
    'ADGRA3': ('NM_145290.4', 128691, 19, 4577, 1.5, 2, 1, 'occupied', 1, 'parallel', 1, 0),
    'ADGRE1': ('NM_001974.5', 52872, 21, 3112, 1.5, 1, 1, 'occupied', 0.5, 'parallel', 1, 0),
    'ADGRF5': ('NM_001098518.2', 69417, 21, 5761, 1.5, 2, 1, 'occupied', 1, 'parallel', 1, 0),
    'ADGRG2': ('NM_001079858.3', 133162, 29, 4684, 1.5, 1, 1, 'occupied', 1, 'parallel', 1, 0),
    'ADGRG7': ('NM_032787.3', 85879, 16, 3128, 1.5, 2, 1, 'occupied', 1, 'parallel', 1, 0),
    'ADGRL4': ('NM_022159.4', 116967, 15, 3539, 1.5, 1, 1, 'occupied', 1, 'parallel', 1, 0),
    'ADH5': ('NM_000671.4', 17811, 9, 2652, 1.5, 2, 1, 'occupied', 4, 'parallel', 1, 0),
    'ADM2': ('NM_001253845.2', 4895, 3, 4213, 1.5, 1, 1, 'occupied', 4, 'parallel', 1, 0),
    'ADM5': ('NM_001101340.2', 982, 2, 788, 1.5, 1, 1, 'occupied', 2, 'parallel', 1, 0),
    'ADSL': ('NM_000026.4', 22868, 13, 4359, 1.5, 2, 1, 'occupied', 1, 'parallel', 1, 0),
    'AEBP1': ('NM_001129.5', 10216, 21, 4097, 1.5, 2, 0.5, 'occupied', 1, 'parallel', 1, 0),
    'AFMID': ('NM_001010982.5', 20341, 11, 1686, 1.5, 1, 1, 'occupied', 1, 'parallel', 1, 0),
    'AFTPH': ('NM_203437.4', 68678, 10, 4098, 1.5, 1, 1, 'occupied', 1, 'parallel', 1, 0),
    'AGGF1': ('NM_018046.5', 34831, 14, 4490, 1.5, 1, 1, 'occupied', 1, 'parallel', 1, 0),
    'AGTPBP1': ('NM_001330701.2', 195416, 26, 4464, 1.5, 2, 1, 'occupied', 1, 'parallel', 1, 0),
    'AHCYL2': ('NM_015328.4', 205182, 17, 5049, 1.5, 1, 1, 'occupied', 1, 'parallel', 1, 0),
    'AIMP2': ('NM_006303.4', 14563, 4, 1198, 1.5, 1, 1, 'occupied', 1, 'parallel', 1, 0),
    'AK4': ('NM_013410.4', 83943, 5, 6845, 1.5, 1, 1, 'occupied', 1, 'parallel', 1, 0),
    'AKR1E2': ('NM_001040177.3', 21856, 10, 1613, 1.5, 2, 0.5, 'occupied', 0.5, 'parallel', 1, 0),
    'ALDH1B1': ('NM_000692.5', 5960, 2, 3028, 1.5, 1, 1, 'occupied', 1, 'parallel', 1, 0),
    'ALDH6A1': ('NM_005589.4', 27607, 12, 5462, 1.5, 2, 1, 'occupied', 1, 'parallel', 1, 0),
    'ALK': ('NM_004304.5', 728813, 29, 6240, 1.5, 2, 1, 'occupied', 1, 'parallel', 1, 0),
    'ALKBH4': ('NM_017621.4', 8626, 3, 2092, 1.5, 2, 1, 'occupied', 1, 'pair', 1, 1744),
    'AMDHD1': ('NM_152435.3', 25390, 9, 2226, 1.5, 1, 1, 'occupied', 1, 'pair', 1, 0),
    'AMIGO1': ('NM_020703.4', 5550, 2, 5130, 1.5, 1, 1, 'occupied', 2, 'pair', 1, 4822),
    'ANKRD54': ('NM_138797.4', 13480, 8, 2087, 1.5, 2, 1, 'occupied', 2, 'pair', 1, 0),
    'ANKRD9': ('NM_152326.4', 8010, 4, 6705, 1.5, 1, 1, 'occupied', 1, 'pair', 1, 6176),
    'ANKS1A': ('NM_015245.3', 202152, 24, 6350, 1.5, 1, 1, 'occupied', 1, 'pair', 1, 0),
    'ANKZF1': ('NM_018089.3', 6874, 14, 2540, 1.5, 1, 1, 'occupied', 1, 'pair', 1, 0),
    'ANTKMT': ('NM_023933.3', 1445, 5, 870, 1.5, 1, 1, 'occupied', 1, 'pair', 1, 0),
    'AP1S3': ('NM_001039569.2', 82257, 5, 3986, 1.5, 2, 1, 'rapid', 2, 'pair', 1, 3425),
    'AP2A2': ('NM_012305.4', 86371, 22, 4587, 1.5, 2, 1, 'occupied', 1, 'pair', 1, 0),
    'APBA3': ('NM_004886.4', 10921, 11, 2176, 1.5, 1, 1, 'occupied', 1, 'pair', 1, 0),
    'APLF': ('NM_173545.3', 112578, 10, 3823, 1.5, 1, 1, 'occupied', 1, 'pair', 1, 2343),
    'APMAP': ('NM_020531.3', 29827, 9, 2202, 1.5, 1, 1, 'occupied', 1, 'pair', 1, 0),
    'APRT': ('NM_000485.3', 2590, 5, 931, 1.5, 1, 1, 'occupied', 1, 'pair', 1, 0),
    'ARCN1': ('NM_001655.5', 30625, 10, 3994, 1.5, 1, 1, 'occupied', 1, 'pair', 1, 0),
    'ARFIP1': ('NM_001025595.3', 132404, 9, 3542, 1.5, 2, 1, 'occupied', 0.5, 'parallel', 1, 0),
    'ARHGEF1': ('NM_004706.4', 24269, 29, 3229, 1.5, 2, 1, 'occupied', 1, 'pair', 1, 0),
    'ARHGEF16': ('NM_014448.4', 26449, 15, 2822, 1.5, 2, 1, 'occupied', 1, 'pair', 1, 0),
    'ARL6IP4': ('NM_018694.4', 2229, 6, 1023, 1.5, 2, 1, 'occupied', 1, 'pair', 1, 0),
    'ARMC5': ('NM_001105247.2', 7665, 6, 3108, 1.5, 1, 1, 'occupied', 1, 'pair', 1, 0),
    'ARPC2': ('NM_152862.3', 37160, 11, 1410, 1.5, 1, 1, 'occupied', 0.5, 'pair', 1, 0),
    'ARPC3': ('NM_001278556.2', 15515, 7, 946, 1.5, 1, 1, 'occupied', 2, 'pair', 1, 0),
    'ARPC4': ('NM_005718.5', 14020, 6, 1433, 1.5, 1, 1, 'occupied', 1, 'pair', 1, 0),
    'ARRDC2': ('NM_015683.2', 5933, 8, 2501, 1.5, 1, 1, 'occupied', 2, 'pair', 1, 0),
    'ARSD': ('NM_001669.4', 25368, 10, 5145, 1.5, 1, 1, 'occupied', 2, 'pair', 1, 3661),
    'ART5': ('NM_053017.5', 3481, 4, 1232, 1.5, 1, 1, 'occupied', 2, 'pair', 1, 0),
    'ASB6': ('NM_017873.4', 7547, 6, 4603, 1.5, 2, 1, 'occupied', 1, 'parallel', 1, 3853),
    'ASPH': ('NM_004318.4', 214037, 25, 5301, 1.5, 2, 1, 'occupied', 1, 'pair', 1, 2954),
    'ASPSCR1': ('NM_024083.4', 39778, 16, 1764, 1.5, 1, 1, 'occupied', 1, 'pair', 1, 0),
    'ATE1': ('NM_001001976.3', 187608, 12, 4895, 1.5, 2, 1, 'rapid', 1, 'pair', 1, 3435),
    'ATF1': ('NM_005171.5', 57062, 7, 2412, 1.5, 1, 1, 'occupied', 1, 'pair', 1, 0),
    'ATF3': ('NM_001674.4', 12015, 4, 1940, 1.5, 1, 1, 'occupied', 2, 'pair', 1, 1418),
    'ATG3': ('NM_022488.5', 29453, 12, 1568, 1.5, 1, 1, 'occupied', 1, 'parallel', 1, 0),
    'ATP6V1E1': ('NM_001696.4', 36614, 9, 1333, 1.5, 1, 1, 'occupied', 1, 'pair', 1, 0),
    'ATPAF2': ('NM_145691.4', 21148, 8, 1553, 1.5, 1, 1, 'occupied', 1, 'pair', 1, 0),
    'ATRN': ('NM_139321.3', 180101, 29, 8651, 1.5, 2, 1, 'rapid', 1, 'pair', 1, 4396),
    'AUH': ('NM_001698.3', 148096, 10, 1574, 1.5, 1, 1, 'occupied', 1, 'pair', 1, 0),
    'BACE2': ('NM_012105.5', 114371, 9, 8567, 1.5, 1, 1, 'occupied', 1, 'pair', 1, 7160),
    'BAMBI': ('NM_012342.3', 5412, 3, 1691, 1.5, 1, 1, 'occupied', 2, 'parallel', 1, 950),
    'BAZ2B': ('NM_013450.4', 297570, 37, 8145, 1.5, 1, 2, 'occupied', 1, 'pair', 1, 0),
    'BCCIP': ('NM_078468.3', 13006, 7, 1234, 1.5, 2, 1, 'occupied', 1, 'pair', 1, 0),
    'BCDIN3D': ('NM_181708.3', 7064, 2, 3226, 1.5, 1, 1, 'occupied', 2, 'pair', 1, 2973),
    'BDH2': ('NM_020139.4', 22243, 10, 2920, 1.5, 1, 1, 'occupied', 1, 'pair', 1, 0),
    'BHMT': ('NM_001713.3', 20480, 8, 2470, 1.5, 1, 1, 'occupied', 1, 'pair', 1, 0),
    'BLM': ('NM_000057.4', 98821, 22, 5240, 1.5, 2, 1, 'rapid', 1, 'pair', 1, 0),
    'BLOC1S1': ('NM_001487.4', 3658, 4, 562, 1.5, 1, 1, 'occupied', 1, 'pair', 1, 0),
    'BLOC1S2': ('NM_173809.5', 13388, 5, 2619, 1.5, 1, 1, 'occupied', 1, 'pair', 1, 0),
    'BLVRA': ('NM_000712.4', 48663, 8, 1074, 1.5, 1, 1, 'occupied', 1, 'pair', 1, 0),
    'BMAL2': ('NM_020183.6', 92451, 17, 6902, 1.5, 2, 1, 'occupied', 1, 'pair', 1, 0),
    'BMS1': ('NM_014753.4', 52143, 23, 7759, 1.5, 2, 1, 'occupied', 2, 'pair', 1, 4072),
    'BRD9': ('NM_023924.5', 29061, 16, 2665, 1.5, 2, 1, 'occupied', 1, 'pair', 1, 0),
    'BTAF1': ('NM_003972.3', 107668, 38, 8361, 1.5, 1, 1, 'occupied', 1, 'pair', 1, 0),
    'BYSL': ('NM_004053.4', 11548, 7, 1718, 1.5, 1, 1, 'occupied', 1, 'parallel', 1, 0),
    'C1GALT1C1': ('NM_001011551.3', 4381, 2, 1636, 1.5, 1, 1, 'occupied', 2, 'parallel', 1, 0),
    'CA11': ('NM_001217.5', 8242, 9, 1715, 1.5, 1, 1, 'occupied', 1, 'pair', 1, 0),
    'CA13': ('NM_198584.3', 38616, 7, 3884, 1.5, 1, 1, 'rapid', 1, 'pair', 1, 0),
    'CACYBP': ('NM_014412.3', 12081, 6, 2869, 1.5, 1, 1, 'occupied', 2, 'parallel', 1, 2105),
    'CALCB': ('NM_000728.4', 5045, 5, 1044, 1.5, 1, 1, 'occupied', 1, 'pair', 1, 0),
    'CALU': ('NM_001219.5', 34042, 7, 5266, 1.5, 1, 1, 'occupied', 2, 'pair', 1, 4338),
    'CAMKK1': ('NM_032294.3', 32739, 16, 3572, 1.5, 1, 1, 'occupied', 1, 'pair', 1, 0),
    'CAP1': ('NM_006367.4', 31920, 13, 2626, 1.5, 1, 1, 'occupied', 1, 'parallel', 1, 0),
    'CAP2': ('NM_006366.3', 164186, 13, 2925, 1.5, 1, 1, 'occupied', 1, 'pair', 1, 0),
    'CAPN7': ('NM_014296.3', 46671, 21, 4348, 1.5, 1, 1, 'rapid', 1, 'pair', 1, 0),
    'CARHSP1': ('NM_014316.4', 16060, 4, 2709, 1.5, 1, 1, 'occupied', 1, 'pair', 1, 0),
    'CARNMT1': ('NM_152420.3', 47504, 8, 4259, 1.5, 1, 1, 'occupied', 1, 'pair', 1, 3079),
    'CARS2': ('NM_024537.4', 64700, 15, 1838, 1.5, 1, 1, 'occupied', 2, 'pair', 1, 0),
    'CASZ1': ('NM_001079843.3', 160043, 21, 7934, 1.5, 1, 1, 'occupied', 1, 'pair', 1, 3456),
    'CATSPERG': ('NM_021185.5', 35114, 29, 3691, 1.5, 1, 1, 'occupied', 1, 'pair', 1, 0),
    'CCDC12': ('NM_001277074.2', 55016, 7, 841, 1.5, 1, 1, 'occupied', 1, 'pair', 1, 0),
    'CCDC32': ('NM_001080792.4', 11944, 4, 1509, 1.5, 1, 1, 'rapid', 1, 'pair', 1, 0),
    'CCDC6': ('NM_005436.5', 117810, 9, 5727, 1.5, 1, 1, 'occupied', 1, 'pair', 1, 4365),
    'CCN1': ('NM_001554.5', 3190, 5, 2278, 1.5, 1, 1, 'occupied', 1, 'parallel', 1, 0),
    'CCN2': ('NM_001901.4', 3197, 5, 2338, 1.5, 1, 1, 'occupied', 1, 'pair', 1, 0),
    'CCNB3': ('NM_033031.3', 147150, 13, 4697, 1.5, 2, 1, 'occupied', 2, 'pair', 1, 0),
    'CCNDBP1': ('NM_012142.5', 11775, 11, 3515, 1.5, 1, 1, 'occupied', 2, 'pair', 1, 2451),
    'CCT3': ('NM_005998.5', 29325, 14, 1977, 1.5, 2, 1, 'occupied', 1, 'parallel', 1, 0),
    'CCT4': ('NM_006430.4', 20572, 14, 2376, 1.5, 1, 1, 'occupied', 1, 'pair', 1, 0),
    'CCT6A': ('NM_001762.4', 12225, 14, 2584, 1.5, 1, 1, 'occupied', 1, 'pair', 1, 0),
    'CDA': ('NM_001785.3', 29807, 4, 809, 1.5, 1, 1, 'occupied', 1, 'pair', 1, 0),
    'CDC123': ('NM_006023.3', 54402, 13, 1321, 1.5, 2, 1, 'occupied', 1, 'pair', 1, 0),
    'CDH7': ('NM_004361.5', 139326, 12, 12136, 1.5, 1, 1, 'occupied', 1, 'pair', 1, 0),
    'CDKN2AIP': ('NM_017632.4', 4429, 3, 3542, 1.5, 1, 1, 'rapid', 1, 'pair', 1, 2977),
    'CDNF': ('NM_001029954.3', 18793, 4, 1390, 1.5, 1, 1, 'occupied', 1, 'pair', 1, 0),
    'CDV3': ('NM_017548.5', 16576, 5, 3351, 1.5, 1, 1, 'occupied', 1, 'parallel', 1, 0),
    'CEBPD': ('NM_005195.4', 1252, 1, 1252, 1.5, 1, 1, 'intronless', 1, 'pair', 1, 0),
    'CELSR2': ('NM_001408.3', 26213, 34, 11015, 1.5, 1, 1, 'occupied', 1, 'pair', 1, 1730),
    'CELSR3': ('NM_001407.3', 26424, 35, 11933, 1.5, 1, 1, 'occupied', 1, 'pair', 1, 0),
    'CEMIP2': ('NM_013390.3', 85148, 24, 6152, 1.5, 2, 1, 'occupied', 2, 'pair', 1, 2028),
    'CENPW': ('NM_001012507.4', 8761, 3, 809, 1.5, 1, 1, 'occupied', 2, 'pair', 1, 0),
    'CENPX': ('NM_001271006.2', 4176, 5, 765, 1.5, 2, 1, 'occupied', 1, 'pair', 1, 0),
    'CEP57L1': ('NM_001271852.3', 78912, 11, 12903, 1.5, 1, 1, 'occupied', 1, 'parallel', 1, 11670),
    'CERS5': ('NM_147190.5', 38081, 10, 2507, 1.5, 1, 1, 'occupied', 1, 'pair', 1, 0),
    'CERS6': ('NM_203463.3', 318863, 10, 6804, 1.5, 1, 1, 'occupied', 1, 'pair', 1, 5625),
    'CES4A': ('NM_001364782.1', 21829, 14, 3145, 1.5, 1, 1, 'occupied', 1, 'pair', 1, 0),
    'CES5A': ('NM_001143685.2', 29220, 13, 2177, 1.5, 2, 1, 'rapid', 2, 'pair', 1, 0),
    'CHAMP1': ('NM_032436.4', 12820, 3, 3799, 1.5, 1, 1, 'occupied', 0.5, 'pair', 1, 3535),
    'CHD9': ('NM_001308319.2', 272507, 39, 11547, 1.5, 2, 1, 'occupied', 1, 'pair', 1, 0),
    'CHN1': ('NM_001822.7', 206573, 13, 3156, 1.5, 1, 0.5, 'occupied', 1, 'pair', 1, 0),
    'CHODL': ('NM_024944.3', 22538, 6, 2545, 1.5, 1, 1, 'rapid', 1, 'pair', 1, 0),
    'CHRDL2': ('NM_001278473.3', 34998, 11, 1908, 1.5, 2, 1, 'occupied', 1, 'parallel', 1, 0),
    'CHST12': ('NM_018641.5', 44874, 2, 15985, 1.5, 1, 1, 'occupied', 0.5, 'pair', 1, 15922),
    'CHTOP': ('NM_015607.4', 12241, 6, 2079, 1.5, 1, 1, 'occupied', 1, 'pair', 1, 0),
    'CLDN12': ('NM_001185072.3', 12494, 4, 3533, 1.5, 2, 1, 'rapid', 2, 'parallel', 1, 3311),
    'CLDND1': ('NM_001040181.2', 7420, 5, 2010, 1.5, 1, 1, 'occupied', 1, 'pair', 1, 0),
    'CLK3': ('NM_001130028.2', 14366, 13, 1854, 1.5, 1, 1, 'occupied', 1, 'pair', 1, 0),
    'CLMP': ('NM_024769.5', 125377, 7, 5032, 1.5, 1, 1, 'rapid', 1, 'pair', 1, 3903),
    'CMAS': ('NM_018686.6', 19451, 8, 1748, 1.5, 2, 1, 'occupied', 1, 'pair', 1, 0),
    'CMIP': ('NM_198390.3', 266955, 21, 4719, 1.5, 1, 1, 'occupied', 1, 'pair', 1, 0),
    'CMTR1': ('NM_015050.3', 48288, 24, 4034, 1.5, 2, 1, 'occupied', 1, 'pair', 1, 0),
    'CNBP': ('NM_003418.5', 16070, 5, 3295, 1.5, 1, 1, 'occupied', 1, 'pair', 1, 0),
    'CNDP2': ('NM_018235.3', 27092, 12, 4975, 1.5, 2, 1, 'rapid', 1, 'pair', 1, 3456),
    'CNN2': ('NM_004368.4', 12458, 7, 2149, 1.5, 1, 1, 'occupied', 1, 'pair', 1, 0),
    'CNNM2': ('NM_017649.5', 171929, 8, 15857, 1.5, 2, 1, 'occupied', 1, 'pair', 1, 13252),
    'CNOT6': ('NM_001370472.1', 83980, 12, 6219, 1.5, 1, 1, 'occupied', 0.5, 'pair', 1, 4371),
    'CNPY2': ('NM_014255.7', 6145, 6, 1450, 1.5, 1, 1, 'occupied', 1, 'pair', 1, 0),
    'COL6A3': ('NM_004369.4', 90147, 44, 10532, 1.5, 1, 1, 'occupied', 1, 'pair', 1, 0),
    'COPA': ('NM_004371.4', 54657, 33, 5318, 1.5, 1, 1, 'occupied', 1, 'parallel', 1, 0),
    'COPB2': ('NM_004766.3', 32242, 22, 3275, 1.5, 2, 1, 'rapid', 1, 'parallel', 1, 0),
    'COPE': ('NM_007263.4', 19874, 10, 1131, 1.5, 2, 1, 'occupied', 1, 'pair', 1, 0),
    'COPG1': ('NM_016128.4', 28168, 24, 3078, 1.5, 1, 1, 'occupied', 1, 'pair', 1, 0),
    'COPG2': ('NM_012133.6', 162511, 24, 3134, 1.5, 1, 1, 'occupied', 1, 'pair', 1, 0),
    'COPRS': ('NM_018405.4', 7374, 4, 868, 1.5, 1, 1, 'occupied', 1, 'pair', 1, 0),
    'COPZ1': ('NM_016057.3', 26716, 9, 1890, 1.5, 1, 1, 'rapid', 1, 'pair', 1, 0),
    'COTL1': ('NM_021149.5', 52483, 4, 1842, 1.5, 2, 1, 'occupied', 1, 'pair', 1, 0),
    'CPA5': ('NM_080385.5', 23915, 13, 1985, 1.5, 1, 1, 'occupied', 1, 'pair', 1, 0),
    'CPAMD8': ('NM_015692.5', 133860, 42, 5983, 1.5, 1, 1, 'occupied', 1, 'pair', 1, 0),
    'CPD': ('NM_001304.5', 91063, 21, 9372, 1.5, 2, 1, 'occupied', 1, 'pair', 1, 5402),
    'CPN1': ('NM_001308.3', 39677, 9, 1855, 1.5, 2, 1, 'occupied', 0.5, 'pair', 1, 0),
    'CPN2': ('NM_001080513.4', 11561, 2, 3025, 1.5, 2, 1, 'rapid', 2, 'pair', 1, 2938),
    'CPPED1': ('NM_018340.3', 144089, 4, 6143, 1.5, 1, 1, 'rapid', 1, 'pair', 1, 5317),
    'CPQ': ('NM_016134.4', 498260, 8, 1932, 1.5, 1, 1, 'rapid', 1, 'pair', 1, 0),
    'CPXM2': ('NM_198148.3', 146169, 14, 3544, 1.5, 1, 1, 'occupied', 2, 'pair', 1, 0),
    'CRB2': ('NM_173689.7', 22557, 13, 5613, 1.5, 2, 1, 'occupied', 2, 'pair', 1, 0),
    'CREBRF': ('NM_153607.3', 82933, 9, 7778, 1.5, 1, 1, 'occupied', 1, 'pair', 1, 5655),
    'CREG1': ('NM_003851.3', 12750, 4, 1969, 1.5, 1, 1, 'occupied', 1, 'pair', 1, 0),
    'CRELD1': ('NM_001077415.3', 11573, 11, 2196, 1.5, 2, 1, 'rapid', 1, 'pair', 1, 0),
    'CRELD2': ('NM_024324.5', 8904, 10, 1428, 1.5, 1, 1, 'occupied', 1, 'pair', 1, 0),
    'CSKMT': ('NM_001043229.2', 2797, 3, 2034, 1.5, 1, 1, 'occupied', 2, 'pair', 1, 1713),
    'CSRNP1': ('NM_033027.4', 11737, 5, 3164, 1.5, 1, 1, 'occupied', 1, 'pair', 1, 0),
    'CSRNP2': ('NM_030809.3', 22392, 5, 4517, 1.5, 2, 1, 'rapid', 2, 'pair', 1, 3465),
    'CST1': ('NM_001898.3', 3374, 3, 749, 1.5, 1, 1, 'rapid', 1, 'pair', 1, 0),
    'CST6': ('NM_001323.4', 1498, 3, 592, 1.5, 1, 1, 'occupied', 2, 'pair', 1, 0),
    'CSTF2T': ('NM_015235.3', 4110, 1, 4110, 1.5, 1, 1, 'intronless', 1, 'pair', 1, 0),
    'CSTL1': ('NM_138283.1', 5246, 4, 736, 1.5, 2, 1, 'occupied', 1, 'pair', 1, 0),
    'CTDSPL': ('NM_001008392.2', 122590, 8, 4753, 1.5, 1, 1, 'rapid', 1, 'pair', 1, 3728),
    'CTDSPL2': ('NM_016396.3', 101410, 13, 6433, 1.5, 2, 1, 'rapid', 1, 'pair', 1, 0),
    'CTSO': ('NM_001334.3', 29749, 8, 2903, 1.5, 1, 1, 'occupied', 1, 'parallel', 1, 0),
    'CWF19L1': ('NM_018294.6', 35341, 14, 2591, 1.5, 1, 1, 'occupied', 0.5, 'pair', 1, 0),
    'DALRD3': ('NM_001009996.3', 3093, 12, 1748, 1.5, 1, 1, 'occupied', 1, 'pair', 1, 0),
    'DARS1': ('NM_001349.4', 79746, 16, 3099, 1.5, 1, 1, 'occupied', 1, 'pair', 1, 0),
    'DAZAP2': ('NM_014764.4', 5108, 4, 2064, 1.5, 1, 1, 'rapid', 1, 'pair', 1, 1604),
    'DBF4B': ('NM_145663.3', 43600, 14, 3015, 1.5, 1, 1, 'occupied', 1, 'pair', 1, 0),
    'DBR1': ('NM_016216.4', 13934, 8, 2662, 1.5, 1, 1, 'occupied', 1, 'pair', 1, 0),
    'DCAF10': ('NM_024345.5', 66868, 7, 7906, 1.5, 1, 1, 'rapid', 1, 'pair', 1, 6525),
    'DCAF16': ('NM_017741.4', 10103, 3, 4547, 1.5, 1, 1, 'occupied', 2, 'pair', 1, 4117),
    'DCAF8': ('NM_015726.4', 46830, 14, 3867, 1.5, 2, 1, 'occupied', 1, 'parallel', 1, 0),
    'DCBLD1': ('NM_001366458.2', 67124, 15, 3614, 1.5, 1, 1, 'occupied', 1, 'pair', 1, 0),
    'DCBLD2': ('NM_080927.4', 105755, 16, 6128, 1.5, 1, 1, 'occupied', 2, 'pair', 1, 3901),
    'DCXR': ('NM_016286.4', 1840, 8, 852, 1.5, 1, 1, 'occupied', 2, 'pair', 1, 0),
    'DDAH1': ('NM_012137.4', 146675, 6, 3939, 1.5, 1, 1, 'occupied', 1, 'pair', 1, 3084),
    'DDX20': ('NM_007204.5', 12100, 11, 3600, 1.5, 1, 1, 'occupied', 1, 'pair', 1, 0),
    'DDX23': ('NM_004818.3', 22408, 17, 3256, 1.5, 1, 1, 'rapid', 2, 'pair', 1, 937),
    'DDX28': ('NM_018380.4', 2317, 1, 2317, 1.5, 1, 1, 'intronless', 1, 'pair', 1, 0),
    'DDX42': ('NM_203499.3', 45148, 18, 3959, 1.5, 2, 1, 'occupied', 0.5, 'pair', 1, 0),
    'DDX51': ('NM_175066.4', 7726, 15, 4702, 1.5, 1, 1, 'occupied', 1, 'parallel', 1, 2705),
    'DDX55': ('NM_020936.3', 18845, 14, 2656, 1.5, 2, 1, 'occupied', 0.5, 'pair', 1, 0),
    'DECR1': ('NM_001359.2', 52157, 10, 2760, 1.5, 1, 1, 'occupied', 1, 'pair', 1, 0),
    'DENND1C': ('NM_024898.4', 14581, 23, 2795, 1.5, 1, 1, 'occupied', 1, 'pair', 1, 0),
    'DENND2A': ('NM_015689.5', 122394, 20, 3874, 1.5, 1, 1, 'occupied', 1, 'pair', 1, 0),
    'DESI2': ('NM_016076.5', 55908, 5, 4017, 1.5, 1, 1, 'occupied', 1, 'pair', 1, 3478),
    'DGUOK': ('NM_080916.3', 32067, 7, 1075, 1.5, 1, 1, 'occupied', 1, 'pair', 1, 0),
    'DHX29': ('NM_019030.4', 51640, 27, 4664, 1.5, 1, 1, 'occupied', 2, 'parallel', 1, 0),
    'DHX32': ('NM_018180.3', 44956, 11, 3050, 1.5, 1, 1, 'occupied', 1, 'pair', 1, 0),
    'DHX34': ('NM_014681.6', 33390, 17, 4338, 1.5, 1, 1, 'occupied', 1, 'pair', 1, 0),
    'DHX37': ('NM_032656.4', 42306, 27, 4559, 1.5, 1, 1, 'occupied', 1, 'pair', 1, 0),
    'DHX38': ('NM_014003.4', 19066, 27, 4323, 1.5, 1, 1, 'occupied', 0.5, 'pair', 1, 0),
    'DHX8': ('NM_004941.3', 41696, 23, 5549, 1.5, 1, 1, 'rapid', 1, 'parallel', 1, 0),
    'DIMT1': ('NM_014473.4', 16652, 12, 2831, 1.5, 1, 1, 'occupied', 1, 'pair', 1, 1799),
    'DKK3': ('NM_001018057.2', 45591, 7, 2525, 1.5, 1, 1, 'occupied', 1, 'parallel', 1, 0),
    'DKK4': ('NM_014420.3', 3167, 4, 896, 1.5, 1, 0.5, 'occupied', 1, 'pair', 1, 0),
    'DMAP1': ('NM_019100.5', 7203, 10, 1742, 1.5, 1, 1, 'occupied', 1, 'pair', 1, 0),
    'DMGDH': ('NM_013391.3', 72111, 16, 3173, 1.5, 2, 1, 'occupied', 1, 'parallel', 1, 0),
    'DNAJC10': ('NM_018981.4', 78208, 24, 20144, 1.5, 1, 1, 'occupied', 1, 'pair', 1, 17344),
    'DNAJC13': ('NM_015268.4', 121531, 56, 7754, 1.5, 2, 1, 'occupied', 1, 'pair', 1, 0),
    'DNAJC7': ('NM_003315.4', 41005, 14, 1806, 1.5, 1, 1, 'occupied', 1, 'pair', 1, 336),
    'DNAJC8': ('NM_014280.3', 32752, 9, 1763, 1.5, 2, 1, 'rapid', 2, 'pair', 1, 0),
    'DNASE1L1': ('NM_001303620.2', 8019, 8, 2610, 1.5, 2, 1, 'occupied', 1, 'pair', 1, 0),
    'DNASE2': ('NM_001375.3', 6241, 6, 1938, 1.5, 2, 1, 'occupied', 1, 'pair', 1, 0),
    'DNPH1': ('NM_006443.3', 3853, 4, 654, 1.5, 1, 1, 'occupied', 2, 'pair', 1, 0),
    'DNTTIP2': ('NM_014597.5', 12923, 7, 5896, 1.5, 1, 1, 'rapid', 1, 'pair', 1, 3661),
    'DOP1A': ('NM_015018.4', 100801, 39, 7957, 1.5, 1, 1, 'occupied', 2, 'pair', 1, 0),
    'DPH6': ('NM_080650.4', 175286, 9, 2098, 1.5, 1, 1, 'occupied', 1, 'pair', 1, 0),
    'DPH7': ('NM_138778.5', 24482, 9, 2302, 1.5, 2, 1, 'occupied', 1, 'parallel', 1, 0),
    'DPP10': ('NM_020868.6', 1403140, 26, 5964, 1.5, 1, 1, 'rapid', 1, 'pair', 1, 3570),
    'DPP7': ('NM_013379.3', 4188, 13, 1601, 1.5, 1, 1, 'occupied', 1, 'pair', 1, 0),
    'DPY19L4': ('NM_181787.3', 73937, 19, 6197, 1.5, 1, 1, 'occupied', 1, 'parallel', 1, 4091),
    'DTD1': ('NM_080820.6', 178591, 6, 3953, 1.5, 1, 1, 'occupied', 1, 'pair', 1, 0),
    'DTD2': ('NM_080664.3', 11471, 3, 2713, 1.5, 1, 1, 'occupied', 2, 'pair', 1, 0),
    'DTWD1': ('NM_001144955.2', 35185, 5, 13699, 1.5, 1, 1, 'occupied', 1, 'pair', 1, 12902),
    'DTX3': ('NM_178502.4', 4979, 7, 2028, 1.5, 1, 1, 'occupied', 1, 'pair', 1, 0),
    'DXO': ('NM_005510.4', 2324, 7, 1469, 1.5, 1, 1, 'occupied', 2, 'pair', 1, 0),
    'DYNC1LI2': ('NM_006141.3', 30717, 13, 4326, 1.5, 1, 1, 'occupied', 1, 'pair', 1, 2930),
    'EAF1': ('NM_033083.7', 15016, 6, 4447, 1.5, 1, 1, 'occupied', 1, 'parallel', 1, 3505),
    'EARS2': ('NM_001083614.2', 36597, 9, 5196, 1.5, 1, 1, 'rapid', 1, 'pair', 1, 3701),
    'ECHS1': ('NM_004092.4', 10870, 8, 1277, 1.5, 1, 1, 'occupied', 1, 'pair', 1, 0),
    'ECI1': ('NM_001919.4', 12186, 7, 1507, 1.5, 1, 1, 'rapid', 2, 'pair', 1, 0),
    'EDRF1': ('NM_001202438.2', 44431, 25, 4483, 1.5, 1, 1, 'occupied', 0.5, 'parallel', 1, 0),
    'EEF1AKMT1': ('NM_001318939.2', 45231, 5, 1054, 1.5, 1, 1, 'occupied', 1, 'pair', 1, 0),
    'EEF1AKMT3': ('NM_015433.3', 9928, 3, 2687, 1.5, 1, 1, 'occupied', 1, 'pair', 1, 2287),
    'EEF1AKMT4': ('NM_032331.4', 9088, 3, 975, 1.5, 1, 1, 'occupied', 1, 'pair', 1, 0),
    'EFL1': ('NM_024580.6', 132502, 20, 3643, 1.5, 1, 1, 'occupied', 0.5, 'pair', 1, 0),
    'EFNB1': ('NM_004429.5', 13140, 5, 3303, 1.5, 1, 1, 'occupied', 1, 'pair', 1, 0),
    'EGFL6': ('NM_015507.4', 63975, 12, 2403, 1.5, 2, 1, 'occupied', 1, 'pair', 1, 0),
    'EGFL7': ('NM_016215.5', 9763, 11, 1759, 1.5, 1, 1, 'occupied', 1, 'pair', 1, 0),
    'EID2': ('NM_153232.4', 1455, 1, 1455, 1.5, 1, 1, 'intronless', 1, 'pair', 1, 0),
    'EIF3K': ('NM_013234.4', 17767, 8, 772, 1.5, 1, 1, 'occupied', 0.5, 'pair', 1, 0),
    'EIF5B': ('NM_015904.4', 63938, 24, 5741, 1.5, 2, 1, 'occupied', 2, 'pair', 1, 0),
    'ELP3': ('NM_018091.6', 98015, 15, 3148, 1.5, 1, 1, 'occupied', 1, 'pair', 1, 0),
    'EMB': ('NM_198449.3', 45097, 9, 4202, 1.5, 1, 1, 'occupied', 1, 'pair', 1, 3099),
    'EMP3': ('NM_001425.3', 5002, 5, 649, 1.5, 1, 1, 'occupied', 1, 'pair', 1, 0),
    'ENGASE': ('NM_001042573.3', 13776, 14, 4603, 1.5, 1, 1, 'rapid', 1, 'pair', 1, 2667),
    'ENOPH1': ('NM_021204.5', 30588, 6, 2083, 1.5, 2, 1, 'occupied', 2, 'pair', 1, 0),
    'ENPP7': ('NM_178543.5', 11277, 6, 2016, 1.5, 1, 1, 'rapid', 1, 'pair', 1, 0),
    'EPHX2': ('NM_001979.6', 54422, 19, 2776, 1.5, 2, 1, 'occupied', 1, 'pair', 1, 0),
    'EPOP': ('NM_001130677.2', 3255, 1, 3255, 1.5, 1, 1, 'intronless', 1, 'pair', 1, 0),
    'ERCC8': ('NM_000082.4', 78617, 12, 9414, 1.5, 1, 1, 'occupied', 0.5, 'pair', 1, 8230),
    'ERGIC2': ('NM_016570.3', 43821, 14, 5033, 1.5, 1, 1, 'occupied', 2, 'pair', 1, 3867),
    'ERI1': ('NM_153332.4', 30442, 7, 4521, 1.5, 1, 1, 'occupied', 1, 'parallel', 1, 3547),
    'ERI3': ('NM_024066.3', 134188, 9, 1733, 1.5, 1, 1, 'occupied', 1, 'pair', 1, 0),
    'EZH1': ('NM_001991.5', 44766, 21, 4633, 1.5, 1, 1, 'occupied', 2, 'parallel', 1, 0),
    'GMPS': ('NM_003875.3', 73371, 16, 8631, 1.5, 2, 1, 'occupied', 1, 'parallel', 1, 0),
    'MATN2': ('NM_002380.5', 167661, 19, 4133, 1.5, 1, 1, 'occupied', 1, 'parallel', 1, 0),
    'MTF2': ('NM_007358.4', 59794, 15, 4075, 1.5, 1, 1, 'occupied', 1, 'parallel', 1, 0),
    'PHF19': ('NM_015651.3', 21538, 15, 4149, 1.5, 1, 1, 'occupied', 0.5, 'parallel', 1, 0),
    'SUPT4H1': ('NM_003168.3', 7024, 5, 1488, 1.5, 1, 1, 'occupied', 1, 'parallel', 1, 0),
    'SUZ12': ('NM_015355.4', 64032, 16, 4495, 1.5, 1, 1, 'occupied', 1, 'parallel', 1, 0),
}

RNA_LOSS = {
    'AAGAB': 0.6931471805599453 / (6 * 10.99489),  # Median hours, S1 row 11
    'AARS2': 0.6931471805599453 / (6 * 9.500304),  # Median hours, S1 row 15
    'AATF': 0.6931471805599453 / (6 * 11.12438),  # Median hours, S1 row 20
    'ACAD10': 0.6931471805599453 / (6 * 12.40722),  # Median hours, S1 row 68
    'ACADSB': 0.6931471805599453 / (6 * 13.99092),  # Median hours, S1 row 74
    'ACP1': 0.6931471805599453 / (6 * 17.13829),  # Median hours, S1 row 97
    'ACSF2': 0.6931471805599453 / (6 * 27.99253),  # Median hours, S1 row 99
    'ACTR6': 0.6931471805599453 / (6 * 11.1067),  # Median hours, S1 row 114
    'ADH5': 0.6931471805599453 / (6 * 18.70687),  # Median hours, S1 row 153
    'ADSL': 0.6931471805599453 / (6 * 35.11368),  # Median hours, S1 row 167
    'AFMID': 0.6931471805599453 / (6 * 16.24869),  # Median hours, S1 row 178
    'AGGF1': 0.6931471805599453 / (6 * 3.993553),  # Median hours, S1 row 186
    'AGTPBP1': 0.6931471805599453 / (6 * 9.053212),  # Median hours, S1 row 197
    'AHCYL2': 0.6931471805599453 / (6 * 11.35979),  # Median hours, S1 row 203
    'AK4': 0.6931471805599453 / (6 * 9.760424),  # Median hours, S1 row 222
    'ALKBH4': 0.6931471805599453 / (6 * 1.706003),  # Median hours, S1 row 273
    'ANKRD9': 0.6931471805599453 / (6 * 9.031628),  # Median hours, S1 row 345
    'ANKS1A': 0.6931471805599453 / (6 * 2.855673),  # Median hours, S1 row 346
    'APBA3': 0.6931471805599453 / (6 * 7.409749),  # Median hours, S1 row 390
    'APRT': 0.6931471805599453 / (6 * 47.6203),  # Median hours, S1 row 414
    'ARFIP1': 0.6931471805599453 / (6 * 7.201701),  # Median hours, S1 row 432
    'ARL6IP4': 0.6931471805599453 / (6 * 40.25593),  # Median hours, S1 row 495
    'ARPC3': 0.6931471805599453 / (6 * 40.14666),  # Median hours, S1 row 518
    'ARPC4': 0.6931471805599453 / (6 * 22.84268),  # Median hours, S1 row 519
    'ASPH': 0.6931471805599453 / (6 * 15.02849),  # Median hours, S1 row 557
    'ATE1': 0.6931471805599453 / (6 * 4.156801),  # Median hours, S1 row 571
    'ATF1': 0.6931471805599453 / (6 * 2.768943),  # Median hours, S1 row 572
    'ATP6V1E1': 0.6931471805599453 / (6 * 13.44867),  # Median hours, S1 row 647
    'ATPAF2': 0.6931471805599453 / (6 * 28.27433),  # Median hours, S1 row 658
    'BAZ2B': 0.6931471805599453 / (6 * 5.092758),  # Median hours, S1 row 728
    'BMS1': 0.6931471805599453 / (6 * 10.81178),  # Median hours, S1 row 800
    'BTAF1': 0.6931471805599453 / (6 * 5.637912),  # Median hours, S1 row 848
    'CACYBP': 0.6931471805599453 / (6 * 12.34186),  # Median hours, S1 row 1327
    'CAMKK1': 0.6931471805599453 / (6 * 2.238064),  # Median hours, S1 row 1342
    'CAP1': 0.6931471805599453 / (6 * 16.8978),  # Median hours, S1 row 1352
    'CAPN7': 0.6931471805599453 / (6 * 8.013067),  # Median hours, S1 row 1359
    'CARHSP1': 0.6931471805599453 / (6 * 9.387692),  # Median hours, S1 row 1371
    'CARS2': 0.6931471805599453 / (6 * 23.57961),  # Median hours, S1 row 1375
    'CCDC12': 0.6931471805599453 / (6 * 3.567942),  # Median hours, S1 row 1427
    'CCT4': 0.6931471805599453 / (6 * 19.01446),  # Median hours, S1 row 1512
    'CDKN2AIP': 0.6931471805599453 / (6 * 1.73749),  # Median hours, S1 row 1601
    'CHST12': 0.6931471805599453 / (6 * 11.28644),  # Median hours, S1 row 1716
    'CLDN12': 0.6931471805599453 / (6 * 3.399452),  # Median hours, S1 row 1757
    'CLDND1': 0.6931471805599453 / (6 * 9.231612),  # Median hours, S1 row 1762
    'CLK3': 0.6931471805599453 / (6 * 2.445522),  # Median hours, S1 row 1775
    'CMAS': 0.6931471805599453 / (6 * 11.87664),  # Median hours, S1 row 1795
    'CNDP2': 0.6931471805599453 / (6 * 20.2046),  # Median hours, S1 row 1806
    'CNNM2': 0.6931471805599453 / (6 * 6.131375),  # Median hours, S1 row 1812
    'COPA': 0.6931471805599453 / (6 * 18.01184),  # Median hours, S1 row 1866
    'COTL1': 0.6931471805599453 / (6 * 37.42971),  # Median hours, S1 row 1892
    'CSRNP2': 0.6931471805599453 / (6 * 1.975093),  # Median hours, S1 row 1993
    'CTDSPL': 0.6931471805599453 / (6 * 9.361341),  # Median hours, S1 row 2011
    'CTSO': 0.6931471805599453 / (6 * 16.89397),  # Median hours, S1 row 2029
    'CWF19L1': 0.6931471805599453 / (6 * 15.13835),  # Median hours, S1 row 2054
    'DBR1': 0.6931471805599453 / (6 * 2.16199),  # Median hours, S1 row 2118
    'DCAF16': 0.6931471805599453 / (6 * 5.691881),  # Median hours, S1 row 2126
    'DCXR': 0.6931471805599453 / (6 * 40.05233),  # Median hours, S1 row 2159
    'DDAH1': 0.6931471805599453 / (6 * 3.720603),  # Median hours, S1 row 2161
    'DDX20': 0.6931471805599453 / (6 * 1.83654),  # Median hours, S1 row 2180
    'DDX23': 0.6931471805599453 / (6 * 7.43579),  # Median hours, S1 row 2182
    'DDX42': 0.6931471805599453 / (6 * 8.093096),  # Median hours, S1 row 2191
    'DDX55': 0.6931471805599453 / (6 * 6.335444),  # Median hours, S1 row 2199
    'DECR1': 0.6931471805599453 / (6 * 40.68987),  # Median hours, S1 row 2207
    'DHX32': 0.6931471805599453 / (6 * 4.092797),  # Median hours, S1 row 2260
    'DHX34': 0.6931471805599453 / (6 * 5.41166),  # Median hours, S1 row 2262
    'DHX8': 0.6931471805599453 / (6 * 4.49085),  # Median hours, S1 row 2270
    'DMAP1': 0.6931471805599453 / (6 * 27.69049),  # Median hours, S1 row 2301
    'DNAJC13': 0.6931471805599453 / (6 * 9.371215),  # Median hours, S1 row 2326
    'DNAJC7': 0.6931471805599453 / (6 * 15.19776),  # Median hours, S1 row 2342
    'DNAJC8': 0.6931471805599453 / (6 * 21.36113),  # Median hours, S1 row 2343
    'DPY19L4': 0.6931471805599453 / (6 * 14.52145),  # Median hours, S1 row 2390
    'DTX3': 0.6931471805599453 / (6 * 10.55008),  # Median hours, S1 row 2416
    'EARS2': 0.6931471805599453 / (6 * 10.81719),  # Median hours, S1 row 2465
    'ECHS1': 0.6931471805599453 / (6 * 38.05564),  # Median hours, S1 row 2474
    'EFNB1': 0.6931471805599453 / (6 * 3.639473),  # Median hours, S1 row 2502
    'EID2': 0.6931471805599453 / (6 * 2.759583),  # Median hours, S1 row 2522
    'EIF5B': 0.6931471805599453 / (6 * 10.01429),  # Median hours, S1 row 2571
    'EMP3': 0.6931471805599453 / (6 * 25.16879),  # Median hours, S1 row 2607
    'ENGASE': 0.6931471805599453 / (6 * 8.392619),  # Median hours, S1 row 2610
    'ENOPH1': 0.6931471805599453 / (6 * 10.79566),  # Median hours, S1 row 2612
    'ERGIC2': 0.6931471805599453 / (6 * 10.47103),  # Median hours, S1 row 2667
    'ERI1': 0.6931471805599453 / (6 * 8.813984),  # Median hours, S1 row 2670
    'EZH1': 0.6931471805599453 / (6 * 5.564119),  # Median hours, S1 row 2736
    'MTF2': 0.6931471805599453 / (6 * 3.457923),  # Median hours, S1 row 5011
    'PHF19': 0.6931471805599453 / (6 * 8.728739),  # Median hours, S1 row 5865
    'SUPT4H1': 0.6931471805599453 / (6 * 10.95219),  # Median hours, S1 row 7916
    'SUZ12': 0.6931471805599453 / (6 * 5.656554),  # Median hours, S1 row 7930
}
