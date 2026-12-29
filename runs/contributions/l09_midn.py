"""Q504T8. PMID 37616343 identifies ubiquitin-independent clearance
of EGR1 by midnolin. Follow exported EGR1 RNA into a mobile nuclear
cohort. Use the existing EP300 promoter reporter (PMC5417816) and
retain its separate RNA output, with no change to p300 synthesis.
Compare reporter RNA and nuclear proteasome access at fixed EGR1
message and variable MIDN. NAB1-masked EGR1 remains protected.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions import translation as tr
from runs.contributions.l04_adarb2 import targets
from runs.contributions.l04_nab1 import exposed
from runs.contributions.l09_nub1 import NubDelivery
from runs.contributions.l09_spop import nuclear_slots
from runs.contributions.l09_turnover import Access, Process
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus


class EgrOccupancy(Component):
    source = (
        "Assume rapid import after translation. Assume 1 T promoter "
        "capture at unit EGR1 and 2 T residence. Only released "
        "protein accessible to MIDN. Keep exchange off for the "
        "original preloaded reporter. Use 1 for a dynamic promoter."
    )
    free: Stock = reads_amount(U)
    empty: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    exchange = parameter(0, within=(0, 1))
    binding = parameter(1 / (U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    bind = cycle(rate=exchange * binding * free * empty,
                 per_cycle=[move(1, empty, bound), spend(1, free)])
    leave = cycle(rate=exchange * off * bound,
                  per_cycle=[move(1, bound, empty), form(1, free)])


class MidnDelivery(NubDelivery):
    source = (
        "One EGR1 per MIDN Catch interaction. Assume MIDN release "
        "on proteasome engagement and borrow NUB1 capture, escape "
        "and delivery scales. No E1 or ubiquitin package used."
    )


engaged = cell.stock(cytosol, "egr1_ribosomes", U)
mobile, vacant, midn, held, busy, products = (
    cell.stock(nucleus, name, U) for name in (
        "available_egr1", "vacant_ep300_reporter", "free_midn", "midn_egr1",
        "proteasome_egr1", "egr1_peptide_units",
    )
)
# Vacant plus exposed plus masked is fixed. Each occupied promoter,
# MIDN complex, busy slot and peptide unit includes one EGR1.
occupancy = EgrOccupancy(free=mobile, empty=vacant, bound=exposed)
parts: tuple[Component, ...] = (
    tr.Translation(message=targets["egr1"][3], free=tr.free, engaged=engaged,
                   product=mobile).named("translate_egr1"),
    occupancy,
    MidnDelivery(shuttle=midn, modifier=mobile, held=held, slot=nuclear_slots, busy=busy),
    Access(pool=exposed).named("egr1_reporter_access"),
    Access(pool=mobile).named("egr1_mobile_access"),
    Access(pool=held).named("midn_egr1_access"),
    Process(bound=busy, free=nuclear_slots, products=products).named("process_egr1"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (engaged, mobile, vacant, midn, held, busy, products)}
