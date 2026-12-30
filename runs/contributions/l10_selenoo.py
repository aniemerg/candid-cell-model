"""A conditional matrix cohort. More SELENOO diverts unmodified
GLUD1 away from ADP-ribosylation and reduces oxidative deamination,
sparing glutamate for EARS2. Each ATP gives one protein-bound AMP
and one PPi. Include adduct loss on retirement in the adenylate balance.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l03_rars2 import ppi
from runs.contributions.l10_exchange import atp_m, adp_m
from runs.contributions.l10_glud1 import (
    retirement,
    MatrixGlutamateOxidation, active, glutamate, alpha_ketoglutarate, ammonium, nad, nadh,
)
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class GludAmpylation(Component):
    source = (
        "Q9BVL4 RHEA:54288, PMID 30270044. Transfer reduced GLUD1 "
        "activity after SelO AMPylation from mouse cells "
        "(doi:10.1038/s41467-025-63014-z) to a human sensitivity case. "
        "One AMP per susceptible catalytic unit, no specific site or "
        "reversal assigned. Choose 0.3/T at 1 U enzyme and 3 U ATP."
    )
    enzyme: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    ppi: Stock = reads_amount(U)
    activity = parameter(0.1 / (U * U * T), nonnegative=True)
    mark = cycle(rate=activity * enzyme * free * atp,
                 per_cycle=[move(1, free, marked), spend(1, atp), form(1, ppi)],
                 publish_extent=True)


enzyme = cell.stock(matrix, "active_selenoo", U)
marked = cell.stock(matrix, "ampylated_glud1", U)
route = GludAmpylation(enzyme=enzyme, free=active, marked=marked, atp=atp_m, ppi=ppi)
# Assume half basal activity with unchanged relative ADP response.
residual = MatrixGlutamateOxidation(
    enzyme=marked, amino=glutamate, keto=alpha_ketoglutarate, nitrogen=ammonium,
    oxidized=nad, reduced=nadh, adp=adp_m, basal=0.125 / (U * U * T),
).named("ampylated_glud1_oxidation")
# Newly supplied SELENOO must acquire Mg(2+) before catalysis.
# The initial competent amount already includes its ligand. bl_cof_selenoo
# releases it on retirement using this same hazard for occupied sites.
from runs.expression_inventory import matrix as selenoo_location
from runs.nuclear_inventory import cell as selenoo_inventory
from runs.contributions.l09_turnover import Access as selenoo_access
selenoo_unloaded = selenoo_inventory.stock(selenoo_location, "selenoo_unloaded", U)
selenoo_retirement = 0.05 / T

parts: tuple[Component, ...] = (
    route, residual,
    synthesis(selenoo_unloaded, 0 * U / T, source="Optional preassembled matrix cohort."),
    degradation(selenoo_unloaded, selenoo_retirement, source="Assumed 20 T lifetime."),
    degradation(marked, retirement, source="Retire GLUD1 with adduct at unmarked rate."),
)
start: dict[Stock, Quantity] = {enzyme: 0 * U, marked: 0 * U}
start[selenoo_unloaded] = 0 * U
parts = (*parts,
    selenoo_access(pool=selenoo_unloaded).named("bl_selenoo_unloaded_access"),
    selenoo_access(pool=enzyme).named("bl_selenoo_competent_access"),
)
