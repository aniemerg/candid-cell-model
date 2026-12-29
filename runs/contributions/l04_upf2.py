"""PMID 16452507. Mammalian SURF–EJC association promotes UPF1
phosphorylation. Resolve the mobile UPF2 contribution to UPF3B-bearing
complexes in addition to the buffered handoff in l04_ejc_smg1.
Assume the mobile adaptor can engage after release factor exchange.
No duplicate phosphorylation of a message. Vary ATP at matched UPF2
to compare delayed adaptor return and UPF3A handoff. Count held in
UPF2, EJC, UPF3B, SMG1C, UPF1 and RNA inventories.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions import l04_ejc_smg1 as junction
from runs.contributions.l05_upf3a import upf2
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class MobileAdaptor(Component):
    source = (
        "Borrow UPF3A capture at 1/(U T) and junction-enhanced SMG1 "
        "turnover. One ATP proxy and simultaneous release as in buffered route."
    )
    adaptor: Stock = reads_amount(U)
    docked: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    kinase: Stock = reads_amount(U)
    reader: Stock = reads_amount(U)
    factor: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    binding = parameter(1 / (U * T), nonnegative=True)
    bridge = cycle(rate=binding * adaptor * docked,
                   per_cycle=[move(1, docked, held), spend(1, adaptor)])
    license = cycle(
        rate=junction.licensing.enhancement * junction.nmd.surveillance.turnover * held * atp,
        per_cycle=[move(1, held, marked), move(1, atp, adp), form(1, adaptor),
                   form(1, kinase), form(1, reader), form(1, factor)],
        publish_extent=True,
    )


held = cell.stock(cytosol, "upf2_ejc_upf3b_smg1c_upf1_rna", U)
parts: tuple[Component, ...] = (
    Access(pool=junction.docked).named("upf2_junction_access"),
    MobileAdaptor(adaptor=upf2, docked=junction.docked, held=held, kinase=junction.nmd.active,
                  reader=junction.ejc.free, factor=junction.upf.upf3b, marked=junction.nmd.marked,
                  atp=junction.energy.atp_c, adp=junction.energy.adp_c),
)
start: dict[Stock, Quantity] = {held: 0 * U}
