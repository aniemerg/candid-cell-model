"""A nuclear polyadenylated PROMPT cohort competing with NEXT.

R-HSA-9933585, human nuclear RNA studies PMID 27871484 and 32075771.
Represent PABPN1 occupancy by one binding unit per poly(A) tail.
The adaptor is a functional ZFC3H1:MTR4 PAXT unit with ZC3H3,
RBM and reader availability buffered. Start after polyadenylation,
assuming writer exchange rapid. Assume CBCA dissociates on release.
When supplying cargo count one CBC and one SRRT per input, as for
NEXT. Include tethered and docked RNA in these totals. Only docked
RNA sequesters RRP6 from spacer disposal and short RNA turnover.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions import l04_next as short, l04_zcchc7 as spacer, l09_srrt as cap
from runs.contributions.l05_cap import CapAccess
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation, synthesis


class PaxtTargeting(short.NextTargeting):
    source = (
        "R-HSA-9933585. Use PABPN1 as the bridge and assume the same 1 T "
        "per stage at unit partners as NEXT, including buffered helicase work."
    )


cargo = cell.stock(nucleus, "cbca_polyadenylated_prompt", U)
pabpn1 = cell.stock(nucleus, "free_pabpn1", U)
adaptor = cell.stock(nucleus, "active_paxt_connection", U)
tethered = cell.stock(nucleus, "paxt_pabpn1_cbca_prompt", U)
docked = cell.stock(nucleus, "exosome_paxt_pabpn1_cbca_prompt", U)
route = PaxtTargeting(
    cargo=cargo, bridge=pabpn1, adaptor=adaptor, tethered=tethered, exosome=spacer.rrp6,
    docked=docked, cbc=cap.free, srrt=cap.srrt, digested=short.digested, remnant=short.remnant,
)
parts: tuple[Component, ...] = (
    route, CapAccess(cap=adaptor).named("paxt_free_access"),
    synthesis(adaptor, 0.1 * U / T, source="Assume balanced supply of assembled PAXT."),
    degradation(adaptor, 0.1 / T, source="Borrow 10 T free NEXT lifetime."),
)
start: dict[Stock, Quantity] = {
    cargo: 0 * U, pabpn1: 1 * U, adaptor: 1 * U, tethered: 0 * U, docked: 0 * U,
}
