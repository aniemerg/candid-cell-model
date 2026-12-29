"""Finite DDR1 occupancy before SHP2 recruitment.

R-HSA-2327738, Q08345 RHEA:10596, PMIDs 9659899 and 9659900.
Select I, II, III, IV and V based on doi:10.1111/febs.15776. Count
one accessible intact triple helix per preassembled receptor unit.
Use the pre-network alpha112 cohort for IV and C processing implicit
for V. No XI activation assumed. Track two phosphorylation equivalents
on one reporter tail per unit. PMID 16611743 identified two tyrosines
needed for SHP2 association. Omit dephosphorylation over this pulse.
"""
from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, form, move, parameter,
    proportional, reads_amount, share, spend,
)
from runs.contributions.l01_pcolce2 import collagen
from runs.contributions.l02_adamts2 import third
from runs.contributions.l02_col2a1 import fibril
from runs.contributions.l02_col4a1 import secreted
from runs.contributions.l02_col5a1 import cut
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class CollagenReceptor(Component):
    source = (
        "Assume 1 T encounters at unit input and 1 T residence in "
        "both phosphorylation states, retaining the earlier 1 U "
        "binding scale. Use the earlier 0.25/T trans-phosphorylation "
        "at unit ATP while occupied. Permit ligand exchange after "
        "priming and lump dissociation into second phosphorylation. "
        "Assume other collagen consumers need the same exposed unit."
    )
    matrix: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    first: Stock = reads_amount(U)
    second: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    primed: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    capture = parameter(1 / (U * T), nonnegative=True)
    off = parameter(1 / T, nonnegative=True)
    turnover = parameter(0.25 / (U * T), nonnegative=True)
    limit = parameter(2 / T, nonnegative=True)
    access = share(held, capacity=limit * held, grant=proportional)
    primed_access = share(primed, capacity=limit * primed, grant=proportional)
    bind = cycle(rate=capture * free * matrix,
                 per_cycle=[move(1, free, held), spend(1, matrix)])
    release = cycle(rate=off * held,
                    per_cycle=[move(1, held, free), form(1, matrix)])
    prime = cycle(rate=turnover * atp * held,
                  per_cycle=[move(1, held, primed), move(1, atp, adp)])
    detach = cycle(rate=off * primed,
                   per_cycle=[move(1, primed, first), form(1, matrix)])
    rebind = cycle(rate=capture * first * matrix,
                   per_cycle=[move(1, first, primed), spend(1, matrix)])
    activate = cycle(rate=turnover * atp * primed,
                     per_cycle=[move(1, primed, second), move(1, atp, adp),
                                form(1, matrix)], publish_extent=True)


class DDR1Docking(Component):
    source = "Allow five unit matrix demands plus turnover and retain 2 T SHP2 residence."
    free: Stock = reads_amount(U)
    first: Stock = reads_amount(U)
    second: Stock = reads_amount(U)
    partner: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    recruit = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    limit = parameter(6 / T, nonnegative=True)
    access = share(free, capacity=limit * free, grant=proportional)
    first_access = share(first, capacity=limit * first, grant=proportional)
    dock = cycle(rate=recruit * second * partner,
                 per_cycle=[move(1, second, bound), spend(1, partner)], publish_extent=True)
    detach = cycle(rate=release * bound, per_cycle=[move(1, bound, second), form(1, partner)])


free, first, second, bound = (
    cell.stock(cytosol, "surface_ddr1_" + state, U)
    for state in ("competent", "one_p", "two_p", "two_p_shp2")
)
shp2 = cell.stock(cytosol, "recruitable_shp2", U)
parts: tuple[Component, ...] = (
    DDR1Docking(free=free, first=first, second=second, partner=shp2, bound=bound),
    synthesis(free, 0 * U / T, source="Optional surface receptor pulse only."),
    degradation(free, 0.05 / T, source="Assume 20 T lifetime of free unmodified units."),
)
start: dict[Stock, Quantity] = {
    free: 0 * U, first: 0 * U, second: 0 * U, bound: 0 * U, shp2: 0.25 * U,
}
for label, matrix in (("i", collagen), ("ii", fibril), ("iii", third), ("iv", secreted), ("v", cut)):
    held = cell.stock(cytosol, "surface_ddr1_collagen_" + label, U)
    primed = cell.stock(cytosol, "surface_ddr1_one_p_collagen_" + label, U)
    start[held] = start[primed] = 0 * U
    parts += (CollagenReceptor(matrix=matrix, free=free, first=first, second=second,
                              held=held, primed=primed, atp=atp_c, adp=adp_c).named("ddr1_" + label),)
# Vary II alongside I. Compare alpha11beta1 contact, LOX and SHP2.
# Count held and primed in each matrix lineage and receptor totals.
# ATP spent = first + sum(primed) + 2(second + bound) from free input.
