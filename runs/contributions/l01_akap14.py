"""Finite axonemal AKAP14 recruitment of a shared RII-alpha dimer.

Q86UN6, PMID 12475942 identifies a 28 kDa type II PKA anchoring
protein enriched in human airway ciliary axonemes. Select existing
mobile RII-alpha dimers for a conditional ciliated epithelial pulse.
Resolve passage separately from anchoring. Do not equate RII
localization with active kinase or infer ciliary beat frequency.

At matched regulatory subunit input vary prelocalized AKAP14 and
compare WAVE2 occupancy and Arp2/3 capture. Include ciliary mobile
and anchored dimers alongside cytosolic and WAVE-bound states.
Each occupied anchor retains one dimer and one AKAP14 site.
"""
from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, reads_amount
from runs.contributions.l02_nrxn2 import TransContact
from runs.contributions.l08_dynein2 import cilium
from runs.contributions.l09_turnover import Access
from runs.contributions.l12_wasf1 import rii
from runs.nuclear_inventory import cell


class RegulatoryTransit(Component):
    source = (
        "Assume reversible passage with 1 T wait in either direction "
        "at equal effective compartment scales. Transport mode unknown."
    )
    mobile: Stock = reads_amount(U)
    inside: Stock = reads_amount(U)
    passage = parameter(1 / T, nonnegative=True)
    enter = flow(source=mobile, target=inside, rate=passage * mobile)
    leave = flow(source=inside, target=mobile, rate=passage * inside)


class AxonemalAnchor(TransContact):
    source = "Match WAVE2 RII association 1/(U T) and 2 T residence."


inside = cell.stock(cilium, "mobile_prkar2a_dimer", U)
site = cell.stock(cilium, "axonemal_akap14", U)
held = cell.stock(cilium, "akap14_prkar2a_dimer", U)
parts: tuple[Component, ...] = (
    RegulatoryTransit(mobile=rii, inside=inside),
    Access(pool=inside).named("ciliary_rii_access"),
    AxonemalAnchor(receptor=inside, sites=site, occupied=held),
)
start: dict[Stock, Quantity] = {inside: 0 * U, site: 0 * U, held: 0 * U}
