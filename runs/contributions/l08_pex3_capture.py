"""Cytosolic PEX3 competes for the same carriers as class I cargo.

Reactome R-HSA-9603801, PMID 11390669 and PMID 19114594. The direct
pathway extrapolates human PEX19 binding rat Pex3. Compare equal PEX3
and PEX26 message pulses with and without available PEX16. Trapping of
carriers upstream of insertion can delay PEX26 protection. Sum newly
translated PEX3 across cytosol, pair, PEX16 complex, free membrane and
PMP-bound membrane forms. Assume negligible turnover over this pulse.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions import translation as tr
from runs.contributions.l02_pex19 import free
from runs.contributions.l08_pex16_dock import loaded
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class Pex3Capture(Component):
    source = (
        "Match illustrative PEX26 binding kinetics and one cargo per "
        "carrier. Use l08_pmp_dock PEX19 allocation and the same shared "
        "ribosome translation timing as PEX26. No ER route for this cohort."
    )
    cargo: Stock = reads_amount(U)
    carrier: Stock = reads_amount(U)
    pair: Stock = reads_amount(U)
    association = parameter(1 / (U * T), nonnegative=True)
    capture = cycle(rate=association * carrier * cargo,
                    per_cycle=[spend(1, carrier), spend(1, cargo), form(1, pair)],
                    publish_extent=True)


message = cell.stock(cytosol, "pex3_mrna", U)
engaged = cell.stock(cytosol, "pex3_ribosomes", U)
cargo = cell.stock(cytosol, "newly_translated_pex3", U)
supply = tr.Translation(message=message, free=tr.free, engaged=engaged,
                        product=cargo).named("translate_pex3")
route = Pex3Capture(cargo=cargo, carrier=free, pair=loaded)
parts: tuple[Component, ...] = (supply, route)
start: dict[Stock, Quantity] = {message: 0 * U, engaged: 0 * U, cargo: 0 * U}
