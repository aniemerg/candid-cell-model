"""Q9C0F1. PMID 32060285 reports CEP44 microtubule binding
and recruitment of POC1B. Treat l08_ccdc15 growth opportunities as
accessible wall sites. CEP295 permissive. Assume competition between
this assisted route and the existing effective basal and CCDC15
pathways. Site occupancy transiently shields the closing window.

At fixed POC1B vary CEP44 and compare incorporated POC1B and CPLANE
availability. Add occupied to the growth-site balance. Count one
retained CEP44 for each assisted incorporation, with its POC1B and
site already counted by built. No duplicate scaffold or growth sites.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share, spend
from runs.contributions.l08_ccdc15 import material, vacant, built
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class WallRecruitment(Component):
    source = __doc__
    free: Stock = reads_amount(U)
    site: Stock = reads_amount(U)
    occupied: Stock = reads_amount(U)
    poc: Stock = reads_amount(U)
    built: Stock = reads_amount(U)
    resident: Stock = reads_amount(U)
    # Match CCDC15 residence and arrival at unit input, with POC1B
    # incorporation matching the 0.5/T closure scale at 1 U.
    limit = parameter(2 / T, nonnegative=True)
    sites = share(site, capacity=limit * site, grant=proportional)
    material_access = share(poc, capacity=limit * poc, grant=proportional)
    exits = share(occupied, capacity=limit * occupied, grant=proportional)
    bind = parameter(1 / (U * T), nonnegative=True)
    off = parameter(1 / T, nonnegative=True)
    assembly = parameter(0.5 / (U * T), nonnegative=True)
    dock = cycle(rate=bind * free * site, per_cycle=[move(1, site, occupied), spend(1, free)])
    leave = cycle(rate=off * occupied, per_cycle=[move(1, occupied, site), form(1, free)])
    stabilize = cycle(rate=assembly * occupied * poc, publish_extent=True,
                      per_cycle=[move(1, occupied, built), spend(1, poc), form(1, resident)])


free = cell.stock(cytosol, "available_cep44", U)
occupied = cell.stock(cytosol, "cep44_open_wall_site", U)
resident = cell.stock(cytosol, "incorporated_cep44", U)
parts: tuple[Component, ...] = (
    WallRecruitment(free=free, site=vacant, occupied=occupied, poc=material, built=built, resident=resident),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (free, occupied, resident)}
