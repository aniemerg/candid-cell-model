"""MAR01801 and MAR01808. PMID 12435734 mammalian TrxR1 in vitro, pH 7.5,
apparent Q10 Km 22 micromolar. Assume accessible plasma membrane
Q10 at 22 micromolar/U. Ignore mitochondrial Q and buffer protons.
Similar rates reported with NADH and NADPH. Assume equal competing
donor midpoints of 1 U and a combined ceiling of 0.1/T per
active dimer including membrane encounters, below the FSP1 reference
at unit amounts. No conversion from specific activity to model time.
Compare FSP1 flux and thioredoxin recycling at fixed total Q plus QH2."""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from cellmodel import move
from runs.contributions.l06_ldh4 import nadh, nad
from runs.contributions.l05_txnrd1 import dimer, nadph, nadp
from runs.contributions.l10_aifm2 import quinone, quinol
from runs.contributions.l09_turnover import Access


class PeripheralQuinone(Component):
    source = __doc__
    enzyme: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    q: Stock = reads_amount(U)
    qh2: Stock = reads_amount(U)
    alternate: Stock = reads_amount(U)
    oxidized: Stock = reads_amount(U)
    turnover = parameter(0.1 / T, nonnegative=True)
    midpoint = parameter(1 * U, within=(0.001, 1000))
    _capacity = turnover * enzyme * q / (q + midpoint) / (donor + alternate + 1 * U)
    use_nadh = cycle(
        rate=_capacity * alternate,
        per_cycle=[move(1, alternate, oxidized), move(1, q, qh2)], publish_extent=True,
    )
    reduce = cycle(
        rate=_capacity * donor,
        per_cycle=[move(1, donor, spent), move(1, q, qh2)], publish_extent=True,
    )



reaction = PeripheralQuinone(
    enzyme=dimer,
    donor=nadph,
    alternate=nadh,
    oxidized=nad,
    spent=nadp,
    q=quinone,
    qh2=quinol,
)
parts: tuple[Component, ...] = (reaction, Access(pool=quinone).named("pm_coq10_access"),)
start: dict[Stock, Quantity] = {

}
