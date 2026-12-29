"""R-HSA-451757 PMIDs 15843475 and 20233749. Model plasma
membrane KIRREL2 and KIRREL3 as alternative extracellular contacts
on one NPHS1 dimer. Assume one partner per dimer, with no inference
of topology across the slit. Keep captured dimers outside KIRREL1
clustering during their residence. Signaling competence of these
alternatives is unresolved. No direct NCK recruitment assigned.

Compare KIRREL1-dependent NCK motif exposure and CASK recruitment
at equal dimer supply with each partner separately. Include both
captured states with free and CASK-bound dimers and the six-motif
equivalents. Keep both surface cohorts closed over this pulse.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l12_nphs1 import dimer
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class NephrinPartner(Component):
    source = "Borrow KIRREL1 unit encounter rate. Use equal 2 T residence for both alternative cohorts."
    partner: Stock = reads_amount(U)
    nephrin: Stock = reads_amount(U)
    occupied: Stock = reads_amount(U)
    on = parameter(1 / (U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    capture = cycle(rate=on * partner * nephrin,
                    per_cycle=[move(1, nephrin, occupied), spend(1, partner)], publish_extent=True)
    detach = cycle(rate=off * occupied, per_cycle=[move(1, occupied, nephrin), form(1, partner)])


kirrel2, kirrel3, pair2, pair3 = states = tuple(
    cell.stock(cytosol, name, U) for name in (
        "surface_kirrel2", "surface_kirrel3", "nphs1_dimer_kirrel2", "nphs1_dimer_kirrel3",
    )
)
parts: tuple[Component, ...] = (
    NephrinPartner(partner=kirrel2, nephrin=dimer, occupied=pair2).named("kirrel2_docking"),
    NephrinPartner(partner=kirrel3, nephrin=dimer, occupied=pair3).named("kirrel3_docking"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
