"""SUMO1 on DDX17 biases competition for free HDAC1.

R-HSA-3900047, PMID 19995069. Select nuclear p72 and the K50 SUMO1
alternative. Assume direct UBC9 transfer with any E3 contribution
implicit. Resolve only the reported increase in HDAC1 association,
without inferring altered enzymatic activity, ER binding or a p68-like
change in lifetime. Hold the tag for the short binding comparison.

Offer 0.5 U free HDAC1 and p72 with matched charged E2. Compare tag
transfer on and off. Follow recruitment of HDAC1 by DNMT3A and
competing HDAC1 tagging. Bound states count once toward both protein
pools. Tagged free plus tagged bound equals discharged UBC9 on this
branch and counts one SUMO1 each. No helicase turnover resolved.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l07_cbx4_sumo import hdac
from runs.contributions.l07_dnmt1_sumo import DNMT1Conjugation
from runs.contributions.l07_hmgn3 import NucleosomeContact
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.contributions.l07_znf131 import EnhancedCapture
from runs.contributions.l09_arf import charged, free
from runs.nuclear_inventory import cell, nucleus


class P72Tag(DNMT1Conjugation):
    source = "R-HSA-3900047. Borrow DNMT1 1/(U T) effective SUMO1 transfer."


class P72Capture(NucleosomeContact):
    source = "PMID 19995069. Assume one HDAC1 per p72, 1/(U T) capture and 2 T dwell."


class P72Marked(EnhancedCapture):
    source = "PMID 19995069. Illustrative doubled association, unchanged dissociation."


p72, tagged, basal, enhanced = (
    cell.stock(nucleus, f"p72_ddx17_{state}", U)
    for state in ("available", "sumo1_k50", "hdac1", "sumo1_k50_hdac1")
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (p72, tagged, basal, enhanced)}
parts: tuple[Component, ...] = (
    P72Tag(loaded=charged, spent=free, reader=p72, modified=tagged),
    P72Capture(reader=hdac, free=p72, bound=basal),
    P72Marked(receptor=hdac, partner=tagged, held=enhanced),
    RemodelerAccess(pool=p72).named("ddx17_p72_access"),
)
