"""CPX-925 (inferred) and CPX-2401. PMID 11073998 supports
human NXF2 export activity. doi:10.1038/s41467-025-61463-0
supports NXF2 interaction with NXT2 and testis enrichment.
Restrict both routes to the optional CFAP61 cohort of l04_nxt2.
Use the same cargo to isolate receptor availability, without
assuming CFAP61 specificity. Compare matched NXF2 with varying
NXT2 for NXF1 use, CFAP61 delivery and CEP112 capture.
Count two of each protein per free or loaded carrier, one message
per occupied carrier. Return intact after transit.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions import l04_nxt2 as cargo, l08_assembly as family
from runs.contributions.l05_cap import CapPartner
from runs.contributions.l09_turnover import Access
from runs.nuclear_inventory import cell, nucleus


class Nxf2Assembly(Component):
    source = "Borrow inferred NXF5 two-pair association and dissociation at 0.5/(U T) and 0.1/T."
    pair: Stock = reads_amount(U)
    carrier: Stock = reads_amount(U)
    association = parameter(0.5 / (U * T), nonnegative=True)
    dissociation = parameter(0.1 / T, nonnegative=True)
    join = cycle(rate=association * pair * pair, per_cycle=[spend(2, pair), form(1, carrier)])
    split = cycle(rate=dissociation * carrier, per_cycle=[spend(1, carrier), form(2, pair)])


free = cell.stock(nucleus, "free_nxf2", U)
parts: tuple[Component, ...] = (
    Access(pool=free).named("nxf2_partner_access"),
    Access(pool=cargo.free).named("nxt2_partner_access"),
)
start: dict[Stock, Quantity] = {free: 0 * U}
for label, partner in (("nxf2_nxt1", family.nxt1), ("nxf2_nxt2", cargo.free)):
    pair = cell.stock(nucleus, label, U)
    carrier = cell.stock(nucleus, label + "_carrier", U)
    loaded = cell.stock(nucleus, label + "_cfap61", U)
    parts += (
        Access(pool=pair).named(label + "_pair_access"),
        Access(pool=carrier).named(label + "_carrier_access"),
        CapPartner(cap=free, partner=partner, occupied=pair, association=1 / (U * T),
                   dissociation=0.25 / T).named(label + "_pairing"),
        Nxf2Assembly(pair=pair, carrier=carrier).named(label + "_assembly"),
        cargo.HostDelivery(nuclear=cargo.incoming, receptor=carrier, loaded=loaded,
                           message=cargo.target.targets["cfap61"][0]).named(label + "_delivery"),
    )
    start.update({pair: 0 * U, carrier: 0 * U, loaded: 0 * U})
