"""R-HSA-77609, PMID 15659357. Assume one active APOBEC1 unit
per A1CF-bearing intestinal APOB RNA. Count units as assembled dimers
following human in vitro association evidence (PMID 8078915), without
requiring that every active complex have this stoichiometry. Only an
optional intestinal pulse is represented. At one cytidine converted per
committed RNA release one ammonia equivalent to the shared pool with
rapid nuclear exchange, buffering water and protons.

Compare 0 and 1 U active enzyme for unedited versus edited cargo
delivery. Count committed in A1CF, enzyme and RNA inventories and
loaded in the TAP inventory. Neither cargo is a lipoprotein particle.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions import l04_a1cf as apo
from runs.contributions.l12_upb1 import ammonium
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation, synthesis


class IntestinalProcessing(Component):
    source = "Assume unit-pool recruitment and conversion each take 1 T, matching export delays."
    enzyme: Stock = reads_amount(U)
    factor: Stock = reads_amount(U)
    occupied: Stock = reads_amount(U)
    committed: Stock = reads_amount(U)
    edited: Stock = reads_amount(U)
    nitrogen: Stock = reads_amount(U)
    capture = parameter(1 / (U * T), nonnegative=True)
    turnover = parameter(1 / T, nonnegative=True)
    engage = cycle(
        rate=capture * occupied * enzyme,
        per_cycle=[spend(1, occupied), spend(1, enzyme), form(1, committed)],
    )
    convert = cycle(
        rate=turnover * committed,
        per_cycle=[spend(1, committed), form(1, factor), form(1, enzyme),
                   form(1, edited), form(1, nitrogen)],
        publish_extent=True,
    )


active = cell.stock(nucleus, "active_apobec1", U)
committed = cell.stock(nucleus, "apobec1_a1cf_apob", U)
edited = cell.stock(nucleus, "intestinal_apob_edited", U)
loaded = cell.stock(nucleus, "tap_apob_edited", U)
message = cell.stock(cytosol, "intestinal_apob_edited", U)
parts: tuple[Component, ...] = (
    IntestinalProcessing(enzyme=active, factor=apo.a1cf, occupied=apo.bound,
                         committed=committed, edited=edited, nitrogen=ammonium),
    apo.cap.CapAccess(cap=apo.bound).named("a1cf_apob_access"),
    apo.cap.CapAccess(cap=active).named("apobec1_access"),
    apo.export.HostDelivery(nuclear=edited, receptor=apo.export.tap.pair, loaded=loaded,
                            message=message).named("apob_edited_delivery"),
    synthesis(active, 0 * U / T, source="Use supplied intestinal enzyme only."),
    degradation(active, 0.1 / T, source="Assume 10 T free enzyme lifetime as for ADAR2 subunits."),
)
start: dict[Stock, Quantity] = {
    active: 0 * U, committed: 0 * U, edited: 0 * U, loaded: 0 * U, message: 0 * U,
}
