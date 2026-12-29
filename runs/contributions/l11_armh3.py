"""Compare ARF1 exchange and ARF4 cargo capture at fixed free GBF1.
Include staged in GBF1 and ARMH3 totals. Rab1B docking remains possible
without ARMH3, allowing competition between staging and direct docking.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l11_gbf1 import free, rab, ready
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class Staging(Component):
    source = (
        "Q5T2E6 PMID 31519766 HeLa C10orf76 association with GBF1 and "
        "cycling on Golgi structures. Assume one available Golgi site "
        "transiently stages one GBF1 before handoff to active Rab1B. "
        "Handoff order and occupancy unresolved. Borrow GBF1 docking "
        "1/(U T) for contacts and 0.5/T escape. Hold total sites fixed."
    )
    site: Stock = reads_amount(U)
    gef: Stock = reads_amount(U)
    staged: Stock = reads_amount(U)
    switch: Stock = reads_amount(U)
    docked: Stock = reads_amount(U)
    association = parameter(1 / (U * T), nonnegative=True)
    escape = parameter(0.5 / T, nonnegative=True)
    capture = cycle(rate=association * site * gef,
                    per_cycle=[move(1, gef, staged), spend(1, site)])
    leave = cycle(rate=escape * staged,
                  per_cycle=[move(1, staged, gef), form(1, site)])
    handoff = cycle(rate=association * staged * switch,
                    per_cycle=[move(1, staged, docked), spend(1, switch), form(1, site)],
                    publish_extent=True)


site = cell.stock(cytosol, "golgi_armh3", U)
staged = cell.stock(cytosol, "golgi_armh3_gbf1", U)
parts: tuple[Component, ...] = (
    Staging(site=site, gef=free, staged=staged, switch=rab, docked=ready),
)
start: dict[Stock, Quantity] = {site: 0 * U, staged: 0 * U}
