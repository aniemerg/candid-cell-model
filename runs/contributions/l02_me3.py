"""Q16798 452031-4 (RHEA:18253), 452044 (matrix), IEA.

Matched human isoform kinetics doi:10.1002/pro.70757 report apparent
malate Km of 0.68 mM for ME3. Borrow this as 0.68 U under a local
illustrative 1 mM/U mapping. Use low NADP+ regime, available divalent
metal and net oxidative direction. Malate access is shared with MDH2
and citrate exchange. Pyruvate enters the existing matrix PDH pool.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l03_slc25a1 import malate_m
from runs.contributions.l03_p5cs import nadp, nadph
from runs.contributions.l03_pdk4 import substrate as pyruvate
from runs.contributions.l10_idh3 import co2
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class MalicEnzymeThree(Component):
    source = "Assume 1/T NADP consumption at 1 U ME3 and saturating malate."
    active: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    gas: Stock = reads_amount(U)
    oxidized: Stock = reads_amount(U)
    reduced: Stock = reads_amount(U)
    half = parameter(0.68 * U, within=(0.001, 1000))
    rate = parameter(1 / (U * T), nonnegative=True)
    convert = cycle(rate=rate * active * oxidized * substrate / (half + substrate),
                    per_cycle=[move(1, substrate, product), form(1, gas), move(1, oxidized, reduced)],
                    publish_extent=True)


active = cell.stock(matrix, "active_me3", U)
route = MalicEnzymeThree(active=active, substrate=malate_m, product=pyruvate,
                        gas=co2, oxidized=nadp, reduced=nadph)
# Newly supplied ME3 must acquire Mg(2+) before catalysis.
# The initial competent amount already includes its ligand. bl_cof_me3
# releases it on retirement using this same hazard for occupied sites.
from runs.expression_inventory import matrix as me3_location
from runs.nuclear_inventory import cell as me3_inventory
from runs.contributions.l09_turnover import Access as me3_access
me3_unloaded = me3_inventory.stock(me3_location, "me3_unloaded", U)
me3_retirement = 0.05 / T

supply = synthesis(me3_unloaded, 0.05 * U / T, source="Assume balanced import at 1 U.")
loss = degradation(me3_unloaded, me3_retirement, source="Borrow l03_pdk4 active lifetime of 20 T.")
parts: tuple[Component, ...] = (route, supply, loss)
start: dict[Stock, Quantity] = {active: 1 * U}
start[me3_unloaded] = 0 * U
parts = (*parts,
    me3_access(pool=me3_unloaded).named("bl_me3_unloaded_access"),
    me3_access(pool=active).named("bl_me3_competent_access"),
)
