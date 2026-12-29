"""P07738 RHEA:17765. Conditional erythroid Rapoport-Luebering
shunt. Count mature dimer catalytic sites once across both activities.
Blood-cell context applies only to this branch. No hemoglobin binding.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, move, parameter, reads_amount
from runs.contributions.l10_gapdh import bpg, pg3
from runs.contributions.l10_nak import phosphate_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class BPGShunt(Component):
    source = (
        "PMC8972806 Table 2 human phosphatase assay pH 7.5, fixed "
        "50 micromolar 2-phosphoglycolate. Apparent 2,3-BPG Km 103 "
        "micromolar gives 1.03 U at 100 micromolar/U. Assume competing "
        "substrates with similar weights and slower hydrolysis to reveal "
        "transient storage. Buffer water, activator and protons."
    )
    sites: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    reserve: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    make = parameter(1 / T, nonnegative=True)
    hydrolysis = parameter(0.2 / T, nonnegative=True)
    _bound = sites / (1 * U + donor + reserve / 1.03)
    divert = flow(source=donor, target=reserve, rate=make * _bound * donor, publish_total=True)
    release = cycle(
        rate=hydrolysis * _bound * reserve / 1.03,
        per_cycle=[move(1, reserve, product), form(1, pi)], publish_extent=True,
    )


active = cell.stock(cytosol, "active_bpgm_sites", U)
reserve = cell.stock(cytosol, "bisphosphoglycerate_2_3", U)
route = BPGShunt(sites=active, donor=bpg, reserve=reserve, product=pg3, pi=phosphate_c)
parts: tuple[Component, ...] = (
    route,
    synthesis(active, 0 * U / T, source="Optional erythroid enzyme cohort, no translation."),
    degradation(active, 0.05 / T, source="Illustrative PGK1-like 20 T mean lifetime."),
)
# Vary BPGM at fixed GAPDH supply and compare PGK1 ATP production.
# Each full shunt turn supplies 3-PG and Pi without phosphorylating ADP.
start: dict[Stock, Quantity] = {active: 0 * U, reserve: 0 * U}
