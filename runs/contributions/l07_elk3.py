"""Unswitched ELK3 competes for the resident SRF fraction at FOS.

P41970, PMID 10369679 supports Net association with CtBP1 and
deacetylase-dependent repression at the FOS response element under
low serum. Select this permissive window with one unactivated ELK3
per SRF dimer. Do not assign the same sign after Ras activation.
Assume occupancy excludes productive ELK1 and retains the site during
CtBP1 recruitment. Resolve the further delay imposed by the second
contact, with HDAC permissive and no specific substrate assigned.

At matched low positive pS383 ELK1 compare ELK3 pulses with equal
CtBP1. Follow FOS message, downstream JUN capture and CtBP1 left for
ZEB1. Both occupied states retain one ELK3 and one existing SRF site.
Only the last retains a CtBP1 unit. Use no extra promoter allocation.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs import accessibility as ac, protein_turnover as pt
from runs.contributions.l04_nkx28 import PromoterBinding
from runs.contributions.l04_tox3 import vacant
from runs.contributions.l07_ctbp import CtBPContact, ctbp1
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.nuclear_inventory import cell, nucleus


class NetContact(CtBPContact):
    source = "PMID 10369679. Borrow ZEB1 CtBP capture 1/(U T) and 2 T residence."


factor, bound, held = (
    cell.stock(nucleus, k, U) for k in ("unswitched_elk3", "fos_srf_elk3", "fos_srf_elk3_ctbp1")
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (factor, bound, held)}
parts: tuple[Component, ...] = (
    pt.synthesis(factor, 0 * U / T, source="Optional unswitched ELK3 input."),
    pt.degradation(factor, 0.1 / T, source="Match ELK1 10 T free lifetime."),
    PromoterBinding(free=factor, vacant=vacant, bound=bound, opened=ac.opened, closed=ac.closed).named("elk3_srf_contact"),
    NetContact(reader=ctbp1, free=bound, bound=held),
    *(RemodelerAccess(pool=s).named(f"elk3_access_{i}") for i, s in enumerate((factor, bound))),
)
