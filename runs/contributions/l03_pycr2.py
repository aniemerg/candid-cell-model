"""MAR08609 Q96C36 RHEA:14111 and RHEA:14109 in biosynthetic direction. PMID 23024808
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
        "1/T capacity. Assume 1 U P5C half response and competitive product "
        "inhibition. Limit P5C exits to 2/T including ALDH4A1."
    )
    enzyme: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    proline: Stock = reads_amount(U)
    phosphorylated: Stock = reads_amount(U)
    nadp: Stock = reads_amount(U)
    reduced: Stock = reads_amount(U)
    nad: Stock = reads_amount(U)
    # PMID 23024808 Table S7, recombinant PYCR2 apparent Ki
    # from P5C Km shifts at saturating cofactor. Use 0.1 mM/U
    # for proline so 0.1 mM maps to 1 U. Extend to both donors.
    # This simple competitive form permits substrate rescue and
    # can understate the steep inhibition in Fig 4C with NADH.
    ki = parameter(1 * U, within=(0.001, 1000))
    half = parameter(2.4 * U, within=(0.001, 1000))
    weight = parameter(2, nonnegative=True)
    turnover = parameter(1 / T, nonnegative=True)
    limit = parameter(2 / T, nonnegative=True)
    access = share(substrate, capacity=limit * substrate, grant=proportional)
    _common = (
        turnover * enzyme * substrate / ((1 * U) * (1 + proline / ki) + substrate)
        / (half + phosphorylated + weight * reduced)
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
# Mathieson PMID 29449567, nondividing human hepatocyte PYCR2
# 22.407 and 22.455 h. Use mean as active-site proxy at 10 min/T.
loss = 0.693147 / (22.431 * 6 * T)
parts: tuple[Component, ...] = (
    route,
    synthesis(active, loss * (1 * U), source="Balanced unit matrix delivery."),
    degradation(active, loss, source="Use hepatocyte proxy for active PYCR2."),
)
# At fixed P5CS input vary active PYCR2. Both extents remove one
# C5 substrate from ALDH4A1 per proline and restore one oxidized donor.
start: dict[Stock, Quantity] = {active: 1 * U, proline: 0 * U}
