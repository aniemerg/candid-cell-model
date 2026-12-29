"""Q6P1K2. PMID 11256947 supports PMF1-NRF2 interaction in human
SSAT transcription. Use available PMF1 in a responsive interphase
context, excluding material already committed to MIS12. Assume
the nuclear acetyl-NRF2 of l07_chd6 remains competent. Resolve
one NRF2 and one PMF1 per productive site. Promoter eligibility
represents a permissive polyamine response, without a measured
endogenous polyamine threshold.

Compare 0 and 0.001 U residual Pol II weight at fixed PMF1.
Follow NQO1 competition for NRF2 and cytosolic SAT1 P21673 supply
to the spermidine and spermine routes. Keep translation and dimer
maturation implicit in the existing supply as for NQO1. Count
one PMF1 and one acetylated NRF2 in each pair or occupied state
and one site per occupied state. No extra acetyl transfer.
"""
from cellmodel import Component, Quantity, Stock, U
from runs import accessibility as ac, protein_turnover as pt
from runs.contributions import l07_chd6 as n, l10_ssat as ssat, transcription as tx, translation as tr
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus


class SatResponse(n.NqoSupply):
    source = "Borrow NQO1 half induction at 0.001 U message and maximum doubling of mature site supply."


factor, pair, vacant, bound = (
    cell.stock(nucleus, key, U) for key in
    ("available_pmf1", "pmf1_nrf2", "sat1_polyamine_site", "sat1_pmf1_nrf2")
)
message = cell.stock(cytosol, "inducible_ssat1_message", U)
inactive = cell.stock(cytosol, "inactive_ssat1_message", U)
supply, = (p for p in ssat.parts if isinstance(p, pt.Synthesis) and p.protein.key == ssat.active.key)
# Match NQO1 capture, 2 T dwell and rapid export for both routes.
parts: tuple[Component, ...] = (
    n.NqoContact(reader=factor, free=n.acetyl, bound=pair).named("pmf1_nrf2_pair"),
    RemodelerAccess(pool=n.acetyl).named("nrf2_partner_access"),
    RemodelerAccess(pool=pair).named("pmf1_nrf2_access"),
    n.NqoSite(free=pair, vacant=vacant, bound=bound, opened=ac.opened, closed=ac.closed).named("pmf1_sat1"),
    n.NqoOutput(productive=ac.productive, actb=tx.actb_available, aldh2=tx.aldh2_available,
                available=bound, message=message).named("pmf1_output"),
    tr.MessageDecay(message=message, inactive=inactive).named("inducible_ssat1_decay"),
    SatResponse(supply=supply.produce, message=message),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (factor, pair, vacant, bound, message, inactive)}
