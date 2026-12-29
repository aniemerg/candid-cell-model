"""Q03154 RHEA:15565, PMID 18222180 human and porcine substrate
kinetics and cultured epithelial cell utilization. Start after
uptake of N-acetyl-L-leucine. Follow hydrolysis with water buffered.
Assume one effective substrate slot per zinc dimer, so engagement
temporarily excludes alanine and methionine salvage. Recycle free
enzyme for existing loss. Compare LARS1 charging, MARS1 substrate
and ACSS2 use. Count bound in leucine, acetyl and ACY1 totals.

At low input and 0.25 U dimer, assume 0.5/T capture and equal
1/T chances of dissociation and chemistry, giving slower net
hydrolysis than the baseline alanine route. No measured U mapping."""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from cellmodel import move
from runs.contributions.l06_acy1 import active, acetate
from runs.contributions.l11_lat2 import leucine
from runs.contributions.l09_turnover import Access


class LeucineSalvage(Component):
    source = __doc__
    substrate: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    enzyme: Stock = reads_amount(U)
    leucine: Stock = reads_amount(U)
    acetate: Stock = reads_amount(U)
    bind = parameter(2 / (U * T), nonnegative=True)
    off = parameter(1 / T, nonnegative=True)
    turnover = parameter(1 / T, nonnegative=True)
    capture = cycle(rate=bind * enzyme * substrate,
                    per_cycle=[move(1, substrate, bound), spend(1, enzyme)])
    dissociate = cycle(rate=off * bound,
                       per_cycle=[move(1, bound, substrate), form(1, enzyme)])
    hydrolyze = cycle(rate=turnover * bound,
                      per_cycle=[move(1, bound, enzyme), form(1, leucine), form(1, acetate)],
                      publish_extent=True)


substrate = cell.stock(cytosol, "n_acetyl_l_leucine", U)
bound = cell.stock(cytosol, "acy1_acetylleucine", U)
reaction = LeucineSalvage(
    substrate=substrate,
    bound=bound,
    enzyme=active,
    leucine=leucine,
    acetate=acetate,
)
parts: tuple[Component, ...] = (reaction, Access(pool=active).named("acy1_dimer_access"),
    Access(pool=bound).named("acy1_leucine_exit"),)
start: dict[Stock, Quantity] = {
    substrate: 0 * U,
    bound: 0 * U,
}
