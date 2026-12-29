"""Human-GEM MAR05999. Follow the proposed AUH side route on
3-methylcrotonyl-CoA from IVD. This C5 hydration retains CoA
and omits carbon fixation. Distinguish it from AUH hydration
of the C6 product of MCCC1:MCCC2. Buffer water.
"""

from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, reads_amount
from runs.contributions.l06_auh import auh
from runs.contributions.l08_ivd import methylcrotonyl
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell


class ShortHydration(Component):
    source = (
        "Use the Human-GEM forward direction only. Assume dilute "
        "activity at 1% of the l06_auh C6 coefficient pending "
        "human substrate-specific rates. Retain the hydrated ester."
    )
    enzyme: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    activity = parameter(0.01 / (U * T), nonnegative=True)
    hydrate = flow(source=substrate, target=product, rate=activity * enzyme * substrate,
                   publish_total=True)


hydrated = cell.stock(matrix, "3_hydroxyisovaleryl_coa", U)
parts: tuple[Component, ...] = (
    ShortHydration(enzyme=auh, substrate=methylcrotonyl, product=hydrated),
)
# At matched IVD output, partition C5 between residual donor,
# hydration, net glycine attachment and carboxylation. Only the
# last branch supplies methylglutaconyl-CoA for HMGCL flux.
start: dict[Stock, Quantity] = {hydrated: 0 * U}
