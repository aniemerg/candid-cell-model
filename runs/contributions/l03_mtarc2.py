"""Q969Z3 RHEA:61644. Conditional endogenous hydroxyarginine turnover.

PMID 21029045 supports reduction of N-omega-hydroxy-L-arginine.
The reported 830 and 400 micromolar Km values concern benzamidoxime
and give no calibration for this reaction. Use the cytosolic face of
the outer membrane. Recovered arginine reaches ARG1 and RARS1. No
assumption about release of intermediates by nitric oxide synthases.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l06_arg1 import arginine
from runs.contributions.l09_turnover import Access
from runs.contributions.l06_ldh4 import nad, nadh
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class HydroxyarginineReturn(Component):
    source = (
        "Assume NADH to CYB5R3 to CYB5B electron transfer, two "
        "single-electron visits per substrate. As for SC5D, assume "
        "rapid second delivery, water and H+ buffered. Choose unit "
        "hydroxyarginine midpoint and 1/T turnover with 2 U reduced "
        "b5. Keep this carrier cohort closed and separate from ER b5."
    )
    enzyme: Stock = reads_amount(U)
    reductase: Stock = reads_amount(U)
    ferric: Stock = reads_amount(U)
    ferrous: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    nadh: Stock = reads_amount(U)
    nad: Stock = reads_amount(U)
    recharge = parameter(0.5 / (U * U * T), nonnegative=True)
    transfer = parameter(0.5 / (U * T), nonnegative=True)
    prime = cycle(
        rate=recharge * reductase * nadh * ferric,
        per_cycle=[spend(1, nadh), spend(2, ferric), form(1, nad), form(2, ferrous)],
        publish_extent=True,
    )
    return_arg = cycle(
        rate=transfer * enzyme * ferrous * substrate / (1 * U + substrate),
        per_cycle=[spend(1, substrate), spend(2, ferrous), form(1, product), form(2, ferric)],
        publish_extent=True,
    )


active, reductase, ferric, ferrous, substrate = (
    cell.stock(cytosol, name, U) for name in (
        "omm_active_mtarc2", "omm_cyb5r3", "omm_ferric_cyb5b", "omm_ferrous_cyb5b",
        "n_omega_hydroxy_l_arginine",
    )
)
route = HydroxyarginineReturn(enzyme=active, reductase=reductase, ferric=ferric, ferrous=ferrous,
                              substrate=substrate, product=arginine, nadh=nadh, nad=nad)
parts: tuple[Component, ...] = (
    route,
    # Policy declared with the stock, in this owner's file: the hydroxyarginine
    # reduction above and the nitrite reduction in l11b_cyb5r3_nitrite both
    # spend the reduced carrier.
    Access(pool=ferrous).named("omm_ferrous_cyb5b_access"),
    *(part for e in (active, reductase) for part in (
        synthesis(e, 0.05 * U / T, source="Assume balanced delivery of unit cofactor-loaded protein."),
        degradation(e, 0.05 / T, source="Borrow LDH-4 illustrative lifetime of 20 T."),
    )),
)
# Add ferric carrier and substrate together to engage this branch.
start: dict[Stock, Quantity] = {
    active: 1 * U, reductase: 1 * U, ferric: 0 * U, ferrous: 0 * U, substrate: 0 * U,
}
