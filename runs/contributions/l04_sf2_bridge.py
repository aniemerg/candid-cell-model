"""PMID 8261509. Both SF2/ASF and SC35 contact U1-70K and U2AF35.
Test alternative bridges on the same early engagements, without
requiring a heterodimer or inferring gene-specific splice outcomes.
Assume the hyperphosphorylated SRSF1 cohort of l04_srpk3 is eligible
and match SC35 rates to isolate competition. At fixed SRSF1 and
precursor signals vary SC35 and follow SRSF1 availability for TREX
loading. Each bridge holds one U1, U2AF and SRSF1 until abort or
SF1 handoff. Retain phosphate on the returned SRSF1.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l04_srsf2 import Access, SrBridge, early
from runs.contributions.l04_srpk3 import ready
from runs.nuclear_inventory import cell, nucleus


parts: tuple[Component, ...] = ()
start: dict[Stock, Quantity] = {}
for label, initial, precursor, occupied, committed in (
    ("actb", early.actb_initial, early.af.tx.actb.precursor, early.u1.actb_u1, early.actb),
    ("aldh2", early.aldh2_initial, early.af.tx.aldh2.precursor, early.u1.aldh2_u1, early.aldh2),
):
    bound = cell.stock(nucleus, label + "_u1_srsf1_u2af", U)
    parts += (
        Access(pool=bound, ceiling=8 / T).named(label + "_sf2_bridge_access"),
        SrBridge(sr=ready, u1=early.u1.free_u1, initial=initial, precursor=precursor,
                 occupied=occupied, bound=bound, sf1=early.sf1, committed=committed).named(label + "_sf2_bridge"),
    )
    start[bound] = 0 * U
