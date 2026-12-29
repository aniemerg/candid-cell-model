"""Localize LOXL1 at finite fibulin-5 sites in an elastic matrix.

Q08397 RHEA:24544. PMID 14745449 reports localization, interaction
and mouse elastic fiber phenotypes. Use an optional fixed cohort of
assembled scaffold sites. Restrict this tracked lysine cohort to local
enzyme access without requiring FBLN5 for intrinsic catalytic activity.
"""
from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, form, move, parameter,
    proportional, reads_amount, share, spend,
)
from runs.contributions.l02_elastin import lys, aldehyde
from runs.contributions.l05_cp import oxygen
from runs.contributions.l06_loxl2 import ammonium
from runs.contributions.l11_pxdn import peroxide
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class ElasticMatrixDocking(Component):
    source = (
        "Assume 1:1 site occupation with matched 1 T capture at unit "
        "enzyme and release. Borrow LOXL4 unit-input 0.25/T oxidation, "
        "water buffered. Allow unit capture plus loss, LOX binding, "
        "oxidation and condensation at the shared lysine budget."
    )
    free: Stock = reads_amount(U)
    site: Stock = reads_amount(U)
    local: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    aldehyde: Stock = reads_amount(U)
    oxygen: Stock = reads_amount(U)
    ammonia: Stock = reads_amount(U)
    peroxide: Stock = reads_amount(U)
    capture = parameter(1 / (U * T), nonnegative=True)
    release = parameter(1 / T, nonnegative=True)
    activity = parameter(0.25 / (U * U * T), nonnegative=True)
    limit = parameter(2 / T, nonnegative=True)
    enzyme_access = share(free, capacity=limit * free, grant=proportional)
    lys_access = share(substrate, capacity=limit * substrate, grant=proportional)
    dock = cycle(rate=capture * free * site, per_cycle=[move(1, free, local), spend(1, site)])
    leave = cycle(rate=release * local, per_cycle=[move(1, local, free), form(1, site)])
    oxidize = cycle(rate=activity * local * substrate * oxygen,
                    per_cycle=[move(1, substrate, aldehyde), spend(1, oxygen),
                               form(1, ammonia), form(1, peroxide)], publish_extent=True)


active = cell.stock(cytosol, "extracellular_holo_loxl1", U)
site = cell.stock(cytosol, "extracellular_elastin_fbln5_site", U)
local = cell.stock(cytosol, "extracellular_elastin_fbln5_loxl1", U)
route = ElasticMatrixDocking(free=active, site=site, local=local, substrate=lys,
                             aldehyde=aldehyde, oxygen=oxygen, ammonia=ammonium, peroxide=peroxide)
parts: tuple[Component, ...] = (
    route,
    synthesis(active, 0.05 * U / T, source="Assume balanced secretion after processing and copper loading."),
    degradation(active, 0.05 / T, source="Borrow LOX 20 T free lifetime."),
)
# At matched positive site, oxygen and lysine inputs vary active LOXL1
# and compare elastin link counts and PXDN marking. Site + local stays
# fixed. Both oxidation extents count toward extracellular H2O2 supply.
start: dict[Stock, Quantity] = {active: 1 * U, site: 0 * U, local: 0 * U}
