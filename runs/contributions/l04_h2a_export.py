"""R-HSA-158481, PMID 15611298. Metazoan histone RNA export can
proceed without SLBP via TAP. Apply this to the already cleaved H2A
subset. Assume an ALY-bearing TREX unit as for H1-0 and the same cap
exchange. Assume cytosolic SLBP capture before productive translation,
with rapid shuttling of available SLBP and cap recycling into a buffered
initiation pool. No second translation or RNA loss route.

Compare matched cleaved inputs under low and unit SLBP for H1-0
export and H2A translation. Include docked and pore in both receptor
and TREX totals and capped in free-plus-bound eIF4E accounting.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, parameter, reads_amount, spend
from runs.contributions import l04_h2a_slbp as h, l04_h10_export as linker
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus


class LateStemLoop(Component):
    source = "Borrow 1 T unit-partner delays from H1-0 export and H2A SLBP recruitment."
    incoming: Stock = reads_amount(U)
    scaffold: Stock = reads_amount(U)
    pair: Stock = reads_amount(U)
    docked: Stock = reads_amount(U)
    pore: Stock = reads_amount(U)
    resident: Stock = reads_amount(U)
    primed: Stock = reads_amount(U)
    factor: Stock = reads_amount(U)
    capped: Stock = reads_amount(U)
    capture = parameter(1 / (U * U * T), nonnegative=True)
    encounter = parameter(1 / (U * T), nonnegative=True)
    load = cycle(
        rate=capture * incoming * scaffold * pair,
        per_cycle=[spend(1, incoming), spend(1, scaffold), spend(1, pair), form(1, docked)],
    )
    transit = flow(source=docked, target=pore, rate=encounter * docked * (resident + primed),
                   publish_total=True)
    release = cycle(
        rate=encounter * pore * factor,
        per_cycle=[spend(1, pore), spend(1, factor), form(1, pair), form(1, scaffold), form(1, capped)],
    )


class LateLicense(Component):
    source = "Assume 1 T at 1 U SLBP as in nuclear capture."
    capped: Stock = reads_amount(U)
    factor: Stock = reads_amount(U)
    slbp: Stock = reads_amount(U)
    template: Stock = reads_amount(U)
    encounter = parameter(1 / (U * T), nonnegative=True)
    license = cycle(
        rate=encounter * capped * slbp,
        per_cycle=[spend(1, capped), spend(1, slbp), form(1, template), form(1, factor)],
    )


docked = cell.stock(nucleus, "tap_aly_h2a", U)
pore = cell.stock(cytosol, "tap_aly_h2a_at_pore", U)
capped = cell.stock(cytosol, "eif4e_h2a", U)
parts: tuple[Component, ...] = (
    Access(pool=h.bare).named("cleaved_h2a_access"),
    LateStemLoop(incoming=h.bare, scaffold=linker.trex.free, pair=h.tap.pair,
                 docked=docked, pore=pore, resident=h.resident, primed=h.primed,
                 factor=linker.factor, capped=capped).named("h2a_aly_export"),
    LateLicense(factor=linker.factor, capped=capped, slbp=h.slbp, template=h.template),
)
start: dict[Stock, Quantity] = {docked: 0 * U, pore: 0 * U, capped: 0 * U}
