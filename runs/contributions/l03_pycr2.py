"""Q96C36 RHEA:14109 in biosynthetic direction. PMID 23024808
compares human PYCR isoforms and supports mitochondrial PYCR2 with
both donors. Use the reported 0.24 mM NADPH Km, not the erythrocyte
0.04 mM value of PMID 2722838. Treat the shared aldehyde pool as
rapidly equilibrating with cyclic P5C. Buffer protons.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, proportional, reads_amount, share, spend
from runs.contributions.l03_p5cs import nadph, nadp
from runs.contributions.l03_oxidation import nadh, nad
from runs.contributions.l05_aldh4a1 import p5c
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class MatrixProline(Component):
    source = (
        "For sensitivity set 1 U NADPH = 0.1 mM and assume twice "
        "the effective weight for NADH at equal amounts to represent "
        "higher activity, not a measured affinity ratio. Share one "
        "1/T capacity. Assume 1 U P5C half response and 1 U product "
        "inhibition scale. Limit P5C exits to 2/T including ALDH4A1."
    )
    enzyme: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    proline: Stock = reads_amount(U)
    phosphorylated: Stock = reads_amount(U)
    nadp: Stock = reads_amount(U)
    reduced: Stock = reads_amount(U)
    nad: Stock = reads_amount(U)
    half = parameter(2.4 * U, nonnegative=True)
    weight = parameter(2, nonnegative=True)
    turnover = parameter(1 / T, nonnegative=True)
    limit = parameter(2 / T, nonnegative=True)
    access = share(substrate, capacity=limit * substrate, grant=proportional)
    _common = (
        turnover * enzyme * substrate / (1 * U + substrate)
        * (1 * U) / (1 * U + proline) / (half + phosphorylated + weight * reduced)
    )
    via_nadph = cycle(
        rate=_common * phosphorylated,
        per_cycle=[spend(1, substrate), spend(1, phosphorylated), form(1, proline), form(1, nadp)],
        publish_extent=True,
    )
    via_nadh = cycle(
        rate=_common * weight * reduced,
        per_cycle=[spend(1, substrate), spend(1, reduced), form(1, proline), form(1, nad)],
        publish_extent=True,
    )


active = cell.stock(matrix, "active_pycr2", U)
proline = cell.stock(matrix, "proline", U)
route = MatrixProline(enzyme=active, substrate=p5c, proline=proline, phosphorylated=nadph,
                      nadp=nadp, reduced=nadh, nad=nad)
parts: tuple[Component, ...] = (
    route,
    synthesis(active, 0.05 * U / T, source="Balanced unit matrix delivery."),
    degradation(active, 0.05 / T, source="Borrow P5CS mean lifetime 20 T."),
)
# At fixed P5CS input vary active PYCR2. Both extents remove one
# C5 substrate from ALDH4A1 per proline and restore one oxidized donor.
start: dict[Stock, Quantity] = {active: 1 * U, proline: 0 * U}
