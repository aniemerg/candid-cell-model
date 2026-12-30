"""PPM1G-dependent return of released 4E-BP1 to cap competition.

O15355 PMID 23814053, cellular and in vitro evidence for 4E-BP1
dephosphorylation and recovery of eIF4E binding. Resolve two effective
pairs in reverse of modeled priming and release. Assume Thr70 removal
accompanies Ser65 loss, then remove the Thr37/46 pair from free
primed protein. This order and direct specificity at every individual
site are unresolved. Include rebinding between steps. Hepatocyte total
copies do not specify cytosolic accessible enzyme.
"""

from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend,
)
from cellmodel import move
from runs.contributions.l05_4ebp1 import primed, released
from runs.contributions.l06_bp1_priming import free
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_nak import phosphate_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class CapInhibitorRecovery(Component):
    source = (
        "Assume 1 U common substrate midpoint and 0.5/T limiting "
        "pair clearance for two serial transfers at the 1 T mTOR "
        "timescale. Buffer water. Count four Pi per complete return."
    )
    enzyme: Stock = reads_amount(U)
    hyper: Stock = reads_amount(U)
    primed: Stock = reads_amount(U)
    bare: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    turnover = parameter(0.5 / T, nonnegative=True)
    _scale = turnover * enzyme / (1 * U + hyper + primed)
    restore = cycle(rate=_scale * hyper,
                    per_cycle=[move(1, hyper, primed), form(2, pi)], publish_extent=True)
    clear = cycle(rate=_scale * primed,
                  per_cycle=[move(1, primed, bare), form(2, pi)], publish_extent=True)


active = cell.stock(cytosol, "active_ppm1g", U)
reaction = CapInhibitorRecovery(enzyme=active, hyper=released, primed=primed, bare=free, pi=phosphate_c)
# Newly supplied PPM1G must acquire Mg(2+) before catalysis.
# The initial competent amount already includes its ligand. bl_cof_ppm1g
# releases it on retirement using this same hazard for occupied sites.
from runs.expression_inventory import cytosol as ppm1g_location
from runs.nuclear_inventory import cell as ppm1g_inventory
from runs.contributions.l09_turnover import Access as ppm1g_access
ppm1g_unloaded = ppm1g_inventory.stock(ppm1g_location, "ppm1g_unloaded", U)
ppm1g_retirement = 0.1 / T

parts: tuple[Component, ...] = (
    reaction,
    Access(pool=primed).named("primed_4ebp1_access"),
    synthesis(ppm1g_unloaded, 0.1 * U / T, source="Assume balanced maturation at 1 U active enzyme."),
    degradation(ppm1g_unloaded, ppm1g_retirement, source="Illustrative mean active lifetime 10 T."),
)
start: dict[Stock, Quantity] = {active: 1 * U, }
start[ppm1g_unloaded] = 0 * U
parts = (*parts,
    ppm1g_access(pool=ppm1g_unloaded).named("bl_ppm1g_unloaded_access"),
)
