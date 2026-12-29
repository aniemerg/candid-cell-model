"""P27448 and P10636. Mobile MARK3 access to soluble four-repeat tau.

PMID 23666762 compares MARK isoforms at Ser262 in cells. Use the
shared repeat-mark state as in l12_ampk_tau. Restrict this comparison
to free tau and accessible cytosolic kinase. No conclusion about
relative isoform rates or the three-repeat branch.

At equal latent MARK3 and 4R translation, vary LKB1 availability.
Compare MAP7D2 capture and calcineurin phosphate release. Each event
transfers one ATP phosphate to one existing tau molecule. The kinase
remains available and turns over with the l05_mark3_mitf cohort.
"""
from cellmodel import Component, Quantity, Stock
from runs.contributions.l01_fscn1 import FascinMark
from runs.contributions.l05_mark3_mitf import enzyme
from runs.contributions.l07_mark1 import tau, marked, atp_c, adp_c


class SolubleTauMark(FascinMark):
    source = (
        "Borrow MARK1 1/(U² T) low-load transfer scale on the "
        "assumption of equal access to soluble substrate. Marked "
        "tau requires the existing reset before lattice association."
    )


parts: tuple[Component, ...] = (
    SolubleTauMark(kinase=enzyme, free=tau, marked=marked, atp=atp_c, adp=adp_c),
)
start: dict[Stock, Quantity] = {}
