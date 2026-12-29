"""PMID 19625297, mammalian cell localization and association.
In a primary cilium pulse start with membrane GDP-Rab8A outside
the basal region instead of preloading l08_rabin8.resting. Compare
PKD2 entry at fixed Rabin8 and varied AHI1. Count one GDP and one
Rab in each mobile or captured unit before handoff. Do not assign
GDI displacement, exchange or Rab synthesis to AHI1.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l08_rabin8 import resting
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class AhiDelivery(Component):
    source = (
        "Assume GDP-loaded membrane cargo reaches the basal AHI1 site "
        "before Rabin8 action. Order and nucleotide state are provisional. "
        "Borrow GDI2 1 T unit-stock capture and 1 T site reset. Ignore "
        "slower destabilization during this conserved Rab pulse."
    )
    site: Stock = reads_amount(U)
    remote: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    local: Stock = reads_amount(U)
    capture = parameter(1 / (U * T), nonnegative=True)
    release = parameter(1 / T, nonnegative=True)
    bind = cycle(rate=capture * site * remote, per_cycle=[move(1, remote, held), spend(1, site)])
    unload = cycle(rate=release * held, per_cycle=[move(1, held, local), form(1, site)],
                   publish_extent=True)


site = cell.stock(cytosol, "basal_ahi1", U)
remote = cell.stock(cytosol, "peripheral_membrane_rab8a_gdp", U)
held = cell.stock(cytosol, "ahi1_rab8a_gdp", U)
parts: tuple[Component, ...] = (AhiDelivery(site=site, remote=remote, held=held, local=resting),)
start: dict[Stock, Quantity] = {site: 0 * U, remote: 0 * U, held: 0 * U}
