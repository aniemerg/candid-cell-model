"""ZC3H4-specific entry into the shared CBCA disposal route.

R-HSA-9935282. Rouvière et al., Molecular Cell 2023, PII
S1097276523003842, show human ARS2 can recruit ZC3H4 and connect
to NEXT during early termination. Represent only the terminated
cohort, with WDR82 and chromatin steps implicit. Avoid assigning
a second termination probability to productive Pol II. The CBCA
substrate is separate from the alternative ZC3H18 pulse to allow
different termination contexts. For matched comparisons reallocate
one shared free CBC and one SRRT per unit of supplied short RNA.

At equal positive input to both routes, compare 0.1 vs 1 U available
ZC3H4. Follow NEXT access by ZC3H18 and spacer exosome availability.
Free plus tethered plus docked conserves ZC3H4. Count both branches
when tracking NEXT, nuclear exosome, CBCA return and digested units.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions import l04_next as disposal, l04_zcchc7 as spacer, l09_srrt as cap
from runs.nuclear_inventory import cell, nucleus


class RestrictorTargeting(disposal.NextTargeting):
    source = (
        "R-HSA-9935282. Assume one competent ZC3H4 per ARS2 cargo. "
        "Borrow ZC3H18 unit-encounter rates and 1 T digestion delay "
        "without assuming experimentally identical affinities."
    )


cargo = cell.stock(nucleus, "cbca_early_terminated_rna", U)
bridge = cell.stock(nucleus, "available_zc3h4", U)
tethered = cell.stock(nucleus, "next_zc3h4_cbca_rna", U)
docked = cell.stock(nucleus, "exosome_next_zc3h4_cbca_rna", U)
route = RestrictorTargeting(
    cargo=cargo, bridge=bridge, adaptor=disposal.adaptor, tethered=tethered,
    exosome=spacer.rrp6, docked=docked, cbc=cap.free, srrt=cap.srrt, digested=disposal.digested,
)
parts: tuple[Component, ...] = (route,)
start: dict[Stock, Quantity] = {cargo: 0 * U, bridge: 1 * U, tethered: 0 * U, docked: 0 * U}
