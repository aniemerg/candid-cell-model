"""Optional length-based completion of translated human protein chains.

Before building a fresh cell, put selected gene symbols in USE_LENGTH.
Use frozenset(PARAMETERS) for the whole table. Select the same genes in
the usual expression scenarios if their protein supply is still lumped.
This module never enables a message, changes a protein supply, or alters
how ribosomes are allocated. A missing or unselected gene retains the
original illustrative 1/T completion coefficient.

The shared Translation component borrows a ribosome at initiation. One
completion consumes one engaged unit, returns one free ribosome and forms
one new chain. The mean residence is L/v seconds for L translated residues
at v residues/s. For this comparison assume 10 minutes per T, so k =
600 v/L per T. At fixed successful initiation flux J in U/T, the steady
engaged amount is J/k in U. The approximation uses one exponential wait
and omits position, local pauses, termination delays and early drop-off.

Morisaki et al., Science 2016, PMID 27313040, measured about 10 residues/s
for reporters in human U2OS cells. Pichon et al., J Cell Biol 2016, PMID
27597760 Fig. 5D, estimated 13.8 residues/s for tagged endogenous POLR2A
in HeLa cells. Both are borrowed scales. They are not measurements of the
listed genes. Use SCALE = "reporter" or "polr2a" to compare all selected
chains at the same speed. The "assigned" choices are illustrative cases.
Differences between choices do not establish gene-specific velocities.

Each row gives full precursor length in residues, suggested scale, human
UniProtKB reviewed accession (2026_04) and RefSeq Select transcript. Lengths
agree with the coding spans excluding the stop in UCSC hg38 ncbiRefSeqSelect
(13 August 2025). Imported proteins still occupy a cytosolic ribosome for
their entire translated length. Processing and assembly remain downstream.
"""
from cellmodel import T


USE_LENGTH: frozenset[str] = frozenset()
SCALE = "assigned"
RESIDUES_PER_SECOND = {"reporter": 10.0, "polr2a": 13.8}
PARAMETERS = {
    'AARS1': (968, 'reporter', 'P49588', 'NM_001605.3'),
    'ADAT1': (502, 'reporter', 'Q9BUB4', 'NM_001324445.2'),
    'BLOC1S1': (153, 'reporter', 'P78537', 'NM_001487.4'),
    'DARS1': (501, 'reporter', 'P14868', 'NM_001349.4'),
    'DBR1': (544, 'reporter', 'Q9UK59', 'NM_016216.4'),
    'DDX51': (666, 'reporter', 'Q8N8A6', 'NM_175066.4'),
    'DDX55': (600, 'reporter', 'Q8NHQ9', 'NM_020936.3'),
    'DHX38': (1227, 'reporter', 'Q92620', 'NM_014003.4'),
    'DHX8': (1220, 'reporter', 'Q14562', 'NM_004941.3'),
    'DIMT1': (313, 'reporter', 'Q9UNQ2', 'NM_014473.4'),
    'DXO': (396, 'reporter', 'O77932', 'NM_005510.4'),
    'EARS2': (523, 'reporter', 'Q5JPH6', 'NM_001083614.2'),
    'EIF5B': (1220, 'reporter', 'O60841', 'NM_015904.4'),
    'FCF1': (198, 'reporter', 'Q9Y324', 'NM_015962.5'),
    'GALM': (342, 'reporter', 'Q96C23', 'NM_138801.3'),
    'GMPS': (693, 'reporter', 'P49915', 'NM_003875.3'),
    'GNL3L': (582, 'reporter', 'Q9NVN8', 'NM_001184819.2'),
    'GOT1': (413, 'reporter', 'P17174', 'NM_002079.3'),
    'GOT2': (430, 'reporter', 'P00505', 'NM_002080.4'),
    'HAUS1': (278, 'reporter', 'Q96CS2', 'NM_138443.4'),
    'HPRT1': (218, 'reporter', 'P00492', 'NM_000194.3'),
    'IARS1': (1262, 'reporter', 'P41252', 'NM_002161.6'),
    'ICE1': (2266, 'reporter', 'Q9Y2F5', 'NM_015325.3'),
    'ITPA': (194, 'reporter', 'Q9BY32', 'NM_033453.4'),
    'LARS1': (1176, 'reporter', 'Q9P2J5', 'NM_020117.11'),
    'LARS2': (903, 'reporter', 'Q15031', 'NM_015340.4'),
    'MARS1': (900, 'reporter', 'P56192', 'NM_004990.4'),
    'MCM6': (821, 'reporter', 'Q14566', 'NM_005915.6'),
    'MRM1': (353, 'reporter', 'Q6IN84', 'NM_024864.5'),
    'MRM2': (246, 'reporter', 'Q9UI43', 'NM_013393.3'),
    'MRM3': (420, 'reporter', 'Q9HC36', 'NM_018146.4'),
    'MTFMT': (389, 'reporter', 'Q96DP5', 'NM_139242.4'),
    'NADK': (446, 'reporter', 'O95544', 'NM_023018.5'),
    'NADSYN1': (706, 'reporter', 'Q6IA69', 'NM_018161.5'),
    'NHP2': (153, 'reporter', 'Q9NX24', 'NM_017838.4'),
    'PARS2': (475, 'reporter', 'Q7L3T8', 'NM_152268.4'),
    'PGM3': (542, 'reporter', 'O95394', 'NM_015599.3'),
    'POLR1B': (1135, 'reporter', 'Q9H9Y6', 'NM_019014.6'),
}


def completion(gene: str):
    """Return the inverse mean time for one engaged ribosome to finish."""
    if gene not in USE_LENGTH or gene not in PARAMETERS:
        return 1 / T
    length, assigned, _, _ = PARAMETERS[gene]
    speed = RESIDUES_PER_SECOND[assigned if SCALE == "assigned" else SCALE]
    return (600 * speed / length) / T
