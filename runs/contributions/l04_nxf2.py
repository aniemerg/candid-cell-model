"""CPX-925 (inferred), PMID 11073998 human NXF2 binds RNA
and supports export. Assume a permissive neuronal comparison
with one GABRA3 per two NXF2:NXT1 pairs and no edit specificity.
This cargo choice tests shared transport without asserting a
specific target relationship. Compare fixed NXT1 and GABRA3 with
varying NXF2 for TAP allocation, editing time and ENDOV substrate.
Count two of each protein in free and loaded carriers. Assume
intact return after transport as for the existing NXF5 route.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions import l04_adar2 as cargo, l08_assembly as family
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


free, pair, carrier, original, edited = (
    cell.stock(nucleus, key, U) for key in
    ("free_nxf2", "nxf2_nxt1", "nxf2_carrier", "nxf2_gabra3_original", "nxf2_gabra3_edited")
)
parts: tuple[Component, ...] = (
    Access(pool=pair).named("nxf2_pair_access"),
    Access(pool=carrier).named("nxf2_carrier_access"),
    Access(pool=cargo.edited).named("gabra3_edited_access"),
    CapPartner(cap=free, partner=family.nxt1, occupied=pair, association=1 / (U * T),
               dissociation=0.25 / T).named("nxf2_pairing"),
    Nxf2Assembly(pair=pair, carrier=carrier),
    cargo.HostDelivery(nuclear=cargo.incoming, receptor=carrier, loaded=original,
                       message=cargo.original).named("nxf2_original_delivery"),
    cargo.HostDelivery(nuclear=cargo.edited, receptor=carrier, loaded=edited,
                       message=cargo.nuclease.message).named("nxf2_edited_delivery"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (free, pair, carrier, original, edited)}
