"""R-HSA-5661126. Resolve PRMT1 occupancy before the second transfer.

Follow the event description and PMID 11448779 for H4R3me2a, despite
the event title naming lysine. The original first transfer supplies
H4R3me1. Allow PRMT1, PRMT6 and PRMT5 to compete for that intermediate.
The new encounter replaces direct PRMT1 completion. No additional mark.

At limiting SAM, the complex can hold one PRMT1 away from H2AR11
and one monomethyl tail away from symmetric completion. Include bound
in each total. Transfer releases one site for TDRD3 and one SAH.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l07_kmt2a import sam, sah
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.contributions.l07_prmt1 import active, mono, asymmetric
from runs.contributions.l07_prmt6_h4 import R3Capture, R3Transfer
from runs.nuclear_inventory import cell, nucleus


bound = cell.stock(nucleus, "prmt1_h4r3me1", U)
parts: tuple[Component, ...] = (
    R3Capture(scaffold=mono, partner=active, assembled=bound).named("prmt1_r3_capture"),
    RemodelerAccess(pool=bound).named("prmt1_r3_bound_access"),
    R3Transfer(complexed=bound, donor=sam, spent=sah, enzyme=active, marked=asymmetric).named("prmt1_r3_second"),
)
start: dict[Stock, Quantity] = {bound: 0 * U}
