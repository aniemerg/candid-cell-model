"""Compare downstream AACS demand at equal tyrosine and TAT input
as oxygen varies. HPD and HGD each consume one O2. HGD retains all
eight carbons through ring opening before FAH divides the chain.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount, spend
from runs.contributions.l05_hpd import acid, oxygen
from runs.contributions.l06_fah import maleyl
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class HomogentisateOpening(Component):
    source = (
        "MAR06774 RHEA:15450. PMC1134795 recombinant human Fe(II) HGD "
        "ordered ternary fit. HGA Kd 20.8 and Km 28.6 micromolar, "
        "oxygen Km 1240 micromolar. Assume 100 micromolar/U locally "
        "for both substrates and borrow HPD ceiling 2/T since measured "
        "216/s has no T mapping. Buffer proton and iron loading."
    )
    enzyme: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    gas: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    kd = parameter(0.208 * U, within=(0.001, 1000))
    km = parameter(0.286 * U, within=(0.001, 1000))
    ko = parameter(12.4 * U, within=(0.001, 1000))
    turnover = parameter(2/T, nonnegative=True)
    _denominator = kd * ko + ko * substrate + km * gas + substrate * gas
    oxidize = cycle(rate=turnover * enzyme * substrate * gas / _denominator,
                    per_cycle=[move(1, substrate, product), spend(1, gas)], publish_extent=True)


active = cell.stock(cytosol, "ferrous_hgd_sites", U)
parts: tuple[Component, ...] = (
    HomogentisateOpening(enzyme=active, substrate=acid, gas=oxygen, product=maleyl),
    synthesis(active, 0 * U/T, source="Optional hepatic HGD site supply."),
    degradation(active, 0.05/T, source="Borrow GSTZ1 effective lifetime 20 T."),
)
start: dict[Stock, Quantity] = {active: 0 * U}
