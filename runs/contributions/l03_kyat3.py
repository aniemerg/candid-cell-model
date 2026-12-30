"""Conditional Q6YP21 beta-lyase branch. R03 497626 (ISS), 497625,
497627 (IEA) and KEGG hsa:56267 EC 4.4.1.13 motivate an illustrative
capacity, not demonstrated human flux. Row 497628 (mitochondria, HTP)
motivates a matrix-accessible fraction by assumption. No physiological
conjugate identity, endogenous supply or measured rate is assigned.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l01_nit2 import ammonium
from runs.contributions.l03_pdk4 import substrate as pyruvate
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class ConditionalBetaLyase(Component):
    source = (
        "RHEA:18121 with water buffered. Track the entire unspecified "
        "substituent with released thiol. Assume dilute turnover with "
        "one 4 T residence at unit PLP-loaded KYAT3. PDC and GLUD1 see "
        "the same matrix carbon and nitrogen inventories."
    )
    enzyme: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    sulfur: Stock = reads_amount(U)
    carbon: Stock = reads_amount(U)
    nitrogen: Stock = reads_amount(U)
    activity = parameter(0.25 / (U * T), nonnegative=True)
    cleave = cycle(rate=activity * enzyme * substrate,
                   per_cycle=[spend(1, substrate), form(1, sulfur), form(1, carbon), form(1, nitrogen)],
                   publish_extent=True)


active = cell.stock(matrix, "competent_kyat3", U)
conjugate = cell.stock(matrix, "cysteine_s_conjugate", U)
thiol = cell.stock(matrix, "kyat3_released_thiol", U)
reaction = ConditionalBetaLyase(enzyme=active, substrate=conjugate, sulfur=thiol,
                                carbon=pyruvate, nitrogen=ammonium)
# Newly supplied KYAT3 must acquire pyridoxal 5'-phosphate before catalysis.
# The initial competent amount already includes its ligand. bl_cof_kyat3
# releases it on retirement using this same hazard for occupied sites.
from runs.expression_inventory import matrix as kyat3_location
from runs.nuclear_inventory import cell as kyat3_inventory
from runs.contributions.l09_turnover import Access as kyat3_access
kyat3_unloaded = kyat3_inventory.stock(kyat3_location, "kyat3_unloaded", U)
kyat3_retirement = 0.05 / T

supply = synthesis(kyat3_unloaded, 0.05 * U / T, source="Assume import and PLP loading balance unit capacity.")
loss = degradation(kyat3_unloaded, kyat3_retirement, source="Borrow the illustrative AADAT 20 T lifetime.")
parts: tuple[Component, ...] = (reaction, supply, loss)
# Reference condition excludes the hypothetical pulse and its products.
start: dict[Stock, Quantity] = {active: 1 * U, conjugate: 0 * U, thiol: 0 * U}
start[kyat3_unloaded] = 0 * U
parts = (*parts,
    kyat3_access(pool=kyat3_unloaded).named("bl_kyat3_unloaded_access"),
    kyat3_access(pool=active).named("bl_kyat3_competent_access"),
)
