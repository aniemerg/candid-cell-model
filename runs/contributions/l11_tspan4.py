"""In the TINAG comparison assign the shared talin-bound receptor to
alpha3beta1 and omit incompatible alpha cohorts. Compare TINAG access
and beta1 recycling. Count one receptor, talin and TSPAN4 position in
each occupied domain. Model reversible partition only.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l03_osbpl2 import surface
from runs.contributions.l12_krit1 import attached
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class DomainPartition(Component):
    source = (
        "O14817 PMID 9360996 NAG-2 co-IP with alpha3beta1 in human "
        "cells supports association, potentially indirect. PMID 31371828 "
        "TSPAN4 and cholesterol domain assembly. Assume surface sterol "
        "promotes local encounter with negligible bulk depletion at a "
        "1 U midpoint. Test transient exclusion from matrix capture "
        "until release. Borrow TINAG 1/(U T) and 0.5/T escape."
    )
    site: Stock = reads_amount(U)
    receptor: Stock = reads_amount(U)
    sterol: Stock = reads_amount(U)
    cluster: Stock = reads_amount(U)
    encounter = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    partition = cycle(rate=encounter * site * receptor * sterol / (1 * U + sterol),
                      per_cycle=[move(1, receptor, cluster), spend(1, site)], publish_extent=True)
    disperse = cycle(rate=release * cluster, per_cycle=[move(1, cluster, receptor), form(1, site)])


site = cell.stock(cytosol, "surface_tspan4_sites", U)
cluster = cell.stock(cytosol, "tspan4_alpha3_beta1_talin", U)
parts: tuple[Component, ...] = (
    DomainPartition(site=site, receptor=attached, sterol=surface, cluster=cluster),
)
start: dict[Stock, Quantity] = {site: 0 * U, cluster: 0 * U}
