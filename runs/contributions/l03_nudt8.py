"""Q8WV74 RHEA:50044, doi:10.1002/1873-3468.13392. Borrow
mouse Nudt8 apparent Km of 150 and 707 micromolar for CoA and
acetyl-CoA respectively. Use SLC25A42 sensitivity scale 100
micromolar/U. Assume sufficient divalent cofactor in the matrix.
Preserve acetyl thioester on its phosphopantetheine fragment.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs import expression_sources
from runs.contributions.l03_pdk4 import coa, acetyl_coa
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class CoADiphosphatase(Component):
    source = (
        "Assume alternative substrates with equal 0.1/T turnover "
        "for slow pool loss relative to SLC25A42 delivery. Buffer "
        "protons and water. Keep PAP distinct from AMP and ADP."
    )
    enzyme: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    acyl: Stock = reads_amount(U)
    pant: Stock = reads_amount(U)
    acetyl: Stock = reads_amount(U)
    pap: Stock = reads_amount(U)
    turnover = parameter(0.1 / T, nonnegative=True)
    _f = free / (1.5 * U)
    _a = acyl / (7.07 * U)
    _available = turnover * enzyme / (1 + _f + _a)
    hydrolyze = cycle(rate=_available * _f,
                      per_cycle=[move(1, free, pant), form(1, pap)], publish_extent=True)
    cleave = cycle(rate=_available * _a,
                   per_cycle=[move(1, acyl, acetyl), form(1, pap)], publish_extent=True)


active, pant, acetyl, pap = (
    cell.stock(matrix, name, U) for name in (
        "active_nudt8", "phosphopantetheine", "acetyl_phosphopantetheine", "pap",
    )
)
route = CoADiphosphatase(enzyme=active, free=coa, acyl=acetyl_coa, pant=pant,
                          acetyl=acetyl, pap=pap)
# Newly supplied NUDT8 must acquire Mg(2+) before catalysis.
# The initial competent amount already includes its ligand. bl_cof_nudt8
# releases it on retirement using this same hazard for occupied sites.
from runs.expression_inventory import matrix as nudt8_location
from runs.nuclear_inventory import cell as nudt8_inventory
from runs.contributions.l09_turnover import Access as nudt8_access
nudt8_unloaded = nudt8_inventory.stock(nudt8_location, "nudt8_unloaded", U)
nudt8_retirement = 0.05 / T

parts: tuple[Component, ...] = (
    route, synthesis(nudt8_unloaded, 0.05 * U / T, source="Assume unit matrix supply balance."),
    degradation(nudt8_unloaded, nudt8_retirement, source="Borrow NUDT6 model lifetime."),
)
# Vary NUDT8 at equal CoA input. Compare PDC and citrate synthase.
# Each diphosphate cleavage gives one PAP and one pantetheine fragment.
start: dict[Stock, Quantity] = {active: 1 * U, pant: 0 * U, acetyl: 0 * U, pap: 0 * U}


# NUDT8 (UniProt Q8WV74, RHEA:50044) supplies the matrix pool read by CoADiphosphatase.
# Combine matrix entry and maturation into one effective transit. Count each completed chain
# once after any delivery steps.
# Resolve a positive source through expression_sources.DETAILED. Keep the original loss.
expression_birth = expression_sources.replace_supply(
    parts, "NUDT8", nudt8_unloaded, route="matrix", existing_message=True,
)
parts = expression_birth.parts
start.update(expression_birth.start)
start[nudt8_unloaded] = 0 * U
parts = (*parts,
    nudt8_access(pool=nudt8_unloaded).named("bl_nudt8_unloaded_access"),
    nudt8_access(pool=active).named("bl_nudt8_competent_access"),
)
