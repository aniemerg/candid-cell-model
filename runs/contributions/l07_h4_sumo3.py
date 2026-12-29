"""R-HSA-4570485. Alternative SUMO3 transfer to the same H4 cohort.

PMID 14578449 supports H4 conjugation. Transfer HDAC1 recruitment
from the fusion assay as in the SUMO1 model. Assume exclusive access
to one unresolved acceptor per eligible tail. Use nuclear SENP6 and
SENP2 as effective editing activities for SUMO3 and SUMO1 respectively.
Neither assignment establishes a specific physiological H4 protease.

Compare changing SENP6 at matched charged UBC9 inputs for SUMO1 access
and HDAC1 availability to MITR. Include each tagged and occupied state
once in the H4 total. Each edit liberates the original modifier after
HDAC1 dissociation. No new lysine specificity or H4 synthesis.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l07_h4_sumo import H4Capture, H4Conjugation, site, hdac
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.contributions.l10_sumo3 import charged, free, mature, senp6
from runs.nuclear_inventory import cell, nucleus


class H4SumoThree(H4Conjugation):
    source = "Borrow 1/(U T) transfer and RXRA 0.5/(U T) SENP6 editing."


tagged = cell.stock(nucleus, "sumo3_h4", U)
bound = cell.stock(nucleus, "sumo3_h4_hdac1", U)
parts: tuple[Component, ...] = (
    H4SumoThree(substrate=site, tagged=tagged, loaded=charged, spent=free, sumo=mature,
                protease=senp6, off=0.5 / (U * T)),
    H4Capture(scaffold=tagged, partner=hdac, assembled=bound).named("sumo3_h4_capture"),
    RemodelerAccess(pool=site).named("h4_sumo_acceptor_access"),
    RemodelerAccess(pool=tagged).named("sumo3_h4_access"),
)
start: dict[Stock, Quantity] = {tagged: 0 * U, bound: 0 * U}
