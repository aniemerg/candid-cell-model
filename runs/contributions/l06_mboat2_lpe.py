"""R-HSA-1482646, 2-acyl LPE is acylated back to PE by an LPEAT
(MBOAT1 or MBOAT2). l06_abhd3_pe cut the sn-1 chain off inner-leaflet PE
with ABHD3 and left that lysolipid with no consumer, saying so. This is
its fate, and with it the leaflet's Lands cycle closes: PE is deacylated
at sn-1 and reacylated there, so the chain at that position can change
without the headgroup leaving the membrane.

Which enzyme and molecular form: the MBOAT-family lysophospholipid
acyltransferase, counted here as one active ER-and-plasma-membrane pool,
acting on 1-lyso-2-acyl PE with oleoyl-CoA as donor. What distinguishes
the changed form downstream: the lysolipid has one chain and is a dead
end in this cell, while the PE it rebuilds is what ATP11A and ATP11C
flip, what surface secreted PLA2 cuts at sn-2 (l06_spla2_pe), and what
GPI and SAMD8 draw on elsewhere; so reacylation returns material to all
of those instead of stranding it. The donor is the shared cytosolic
oleoyl-CoA of l06_scd5 with its allocation in l01_lpeat2, so this
competes with the plasmalogen, glycerolipid and PG routes for it, and
each transfer releases one free CoA to l01_naa80.

The acyl chain put back is oleoyl, not the myristoyl ABHD3 removed, so
the cycle is a remodelling and not a reversal: that is the point of the
Lands cycle, and it is why the two steps use different donors. MBOAT1
and MBOAT2 are not resolved from each other, and their reported
preference between PE and PS is left out, not set to zero.
Implemented and parse-checked only. Not exercised in a run.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l01_naa80 import coa
from runs.contributions.l03_gpat3 import OleoylLPAAcylation
from runs.contributions.l06_abhd3_pe import product as lyso
from runs.contributions.l06_scd5 import oleoyl
from runs.contributions.l09_turnover import Access
from runs.contributions.l11_atp11a import inner_pe
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class LysoPeAcylation(OleoylLPAAcylation):
    source = (
        "R-HSA-1482646 with MBOAT1 and MBOAT2 as the catalyst group and "
        "PMID 19351971, 18287005, 18458083 and 18195019 among its "
        "references, as recalled and not re-read here: both enzymes "
        "acylate lysophosphatidylethanolamine, MBOAT2 preferring oleoyl "
        "donors. No rate is taken from them. Borrowed: the dilute "
        "1/(U U T) acyl transfer of the GPAT and AGPAT steps of this "
        "cell, as l06_agpat5 and l06_crls1_lpg also use. Assumed: one "
        "donor and one acceptor per transfer with the enzyme retained, "
        "the whole sn-1 lysolipid pool eligible, and no resolution "
        "between the two isoforms or between their headgroup "
        "preferences. Protons buffered."
    )


# Owned here: the active acyltransferase. The lysolipid keeps its owner
# (l06_abhd3_pe), inner-leaflet PE keeps l11_atp11a with the policy added
# there, oleoyl-CoA keeps l06_scd5 with its allocation in l01_lpeat2 and
# free CoA keeps l01_naa80.
active = cell.stock(cytosol, "active_lpeat_mboat2", U)
parts: tuple[Component, ...] = (
    LysoPeAcylation(active=active, donor=oleoyl, acceptor=lyso, product=inner_pe,
                    released=coa).named("l06_mboat2_lpe_acylation"),
    Access(pool=active).named("l06_mboat2_active_access"),
    synthesis(active, 0.05 * U / T, source="Assume balanced supply at 1 U, as for LPEAT2 in l01_lpeat2."),
    degradation(active, 0.05 / T, source="Borrow the 50 T lifetime used for LPEAT2."),
)
start: dict[Stock, Quantity] = {active: 1 * U}
