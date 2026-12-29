"""Arfaptin-2 BAR dimers compete with golgin-245 for active TGN ARL1.

Compare PHETA carrier fusion at fixed ARFRP1 and ARL1. Count a single
ARL1 in partial, two in docked and one dimer throughout. ARL1 retains
GTP under the short-pulse convention of l11_arfrp1.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share, spend
from runs.contributions.l11_arfrp1 import local
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class ArfaptinRecruitment(Component):
    source = (
        "Reactome R-HSA-6814094 PMID 22679020 two symmetric ARL1 sites "
        "per ARFIP2 BAR homodimer. Assume independent sites and no Rac1 "
        "occupancy. Borrow golgin-245 association and release per site, "
        "weight by remaining sites and permit 2/T single-state access. "
        "Stable pulse as for golgin, no hour-to-T calibration."
    )
    arl1: Stock = reads_amount(U)
    dimer: Stock = reads_amount(U)
    partial: Stock = reads_amount(U)
    docked: Stock = reads_amount(U)
    limit = parameter(2 / T, nonnegative=True)
    access = share(partial, capacity=limit * partial, grant=proportional)
    association = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    first = cycle(rate=2 * association * arl1 * dimer,
                  per_cycle=[move(1, dimer, partial), spend(1, arl1)])
    detach = cycle(rate=release * partial, per_cycle=[move(1, partial, dimer), form(1, arl1)])
    second = cycle(rate=association * arl1 * partial,
                   per_cycle=[move(1, partial, docked), spend(1, arl1)], publish_extent=True)
    loosen = cycle(rate=2 * release * docked, per_cycle=[move(1, docked, partial), form(1, arl1)])


dimer, partial, docked = (
    cell.stock(cytosol, name, U) for name in ("arfip2_dimer", "arfip2_single_arl1", "arfip2_double_arl1")
)
parts: tuple[Component, ...] = (
    ArfaptinRecruitment(arl1=local, dimer=dimer, partial=partial, docked=docked),
)
start: dict[Stock, Quantity] = {dimer: 0 * U, partial: 0 * U, docked: 0 * U}
