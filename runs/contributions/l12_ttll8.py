"""A6PVC2 RHEA:67180. Extend the TTLL3/8 pulse to alpha tails.

PMC12340829 in vitro reconstitution supports TTLL8 initiation on both
alpha and beta tubulin. PMC4498056 summarizes beta preference. Borrow
substrate range and direction only. Represent one eligible alpha site
per tail, distinct from the beta site of l12_ttll3. Assume overlap with
the TTLL1 initiation site, without claiming all positions compete.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share, spend
from runs.contributions.l12_ttll1 import bare
from runs.contributions.l12_ttll3 import enzyme, glycine, atp_c, adp_c, phosphate_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class AlphaGlycylation(Component):
    source = (
        "Reuse the active TTLL3/8 equivalents and existing turnover. Set "
        "fraction to one for pure TTLL8 or zero for the beta-only "
        "reference scenario. Neglect site saturation at low tail levels. "
        "Assume half the beta ligation hazard per U enzyme, Mg available "
        "and protons buffered. Do not extend the branch in human cells."
    )
    pooled: Stock = reads_amount(U)
    tail: Stock = reads_amount(U)
    modified: Stock = reads_amount(U)
    gly: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    fraction = parameter(1, within=(0, 1))
    limit = parameter(2 / T, nonnegative=True)
    access = share(tail, capacity=limit * tail, grant=proportional)
    ligation = parameter(0.5 / (U * U * U * T), nonnegative=True)
    add = cycle(rate=ligation * fraction * pooled * tail * gly * atp,
                per_cycle=[move(1, tail, modified), spend(1, gly), move(1, atp, adp), form(1, pi)],
                publish_extent=True)


modified = cell.stock(cytosol, "alpha_tubulin_branch_gly", U)
route = AlphaGlycylation(pooled=enzyme, tail=bare, modified=modified, gly=glycine,
                         atp=atp_c, adp=adp_c, pi=phosphate_c)
parts: tuple[Component, ...] = (route,)
# Compare TTLL6 primer supply across TTLL8 fractions. Each product holds
# one alpha site and one glycine. No extra polymer or enzyme stock.
start: dict[Stock, Quantity] = {modified: 0 * U}
