"""Reactome 99 R-HSA-3928612. O60229 and PMID 18031682 support
a neuronal Kalirin-7 to RAC1 pulse. Use active recruited GEF with
localization implicit. Feed l11_armus.rac under the assumption that
active RAC1 can redistribute to that effector pool. No kinase charge.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l09_turnover import shared_draws
from runs.contributions.l10_cyclase import gtp, gdp
from runs.contributions.l10_nak import phosphate_c
from runs.contributions.l11_armus import rac
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class RacExchange(Component):
    source = (
        "Assume GTP-rich forward exchange at 1/T with unit active GEF "
        "and donor. Intrinsic hydrolysis is assumed fourfold slower. "
        "The incoming GTP remains bound until reset. Buffer water and "
        "ignore GDI partition for this membrane-accessible pulse."
    )
    gef: Stock = reads_amount(U)
    inactive: Stock = reads_amount(U)
    active: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    released: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    exchange = parameter(1 / (U * U * T), nonnegative=True)
    hydrolysis = parameter(0.25 / T, nonnegative=True)
    load = cycle(rate=exchange * gef * inactive * donor,
                 per_cycle=[move(1, inactive, active), move(1, donor, released)], publish_extent=True)
    reset = cycle(rate=hydrolysis * active,
                  per_cycle=[move(1, active, inactive), form(1, pi)], publish_extent=True)


gef = cell.stock(cytosol, "active_kalirin7", U)
inactive = cell.stock(cytosol, "rac1_gdp", U)
reaction = RacExchange(gef=gef, inactive=inactive, active=rac, donor=gtp, released=gdp, pi=phosphate_c)
parts: tuple[Component, ...] = (
    reaction,
    synthesis(gef, 0 * U / T, source="Optional neuronal GEF pulse."),
    degradation(gef, 0.1 / T, source="Borrow 10 T FGD5 residence."),
)
# RAC1-GTP is now dynamic even for an initially active pulse. Include
# both forms with bound guanine in addition to the free nucleotide pool.
start: dict[Stock, Quantity] = {gef: 0 * U, inactive: 0 * U}

parts = (*parts, *shared_draws(gef))
