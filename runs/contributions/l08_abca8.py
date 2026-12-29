"""MAR09906. Reverse GEM direction per PMID 29300488.
Full-length human ABCA8 in HEK293 cells supported taurocholate
efflux. Assign the sinusoidal destination following liver
localization. Distinguish canalicular BSEP, and omit cholesterol
competition in this single-substrate comparison.

At fixed OATP1B1 input drive, vary basolateral ABCA8 and compare
net sinusoidal removal and BSEP secretion. Sum taurocholate across
the three existing pools. Each return to the sinusoid costs one
ATP to ADP plus phosphate by assumption, separate from BSEP use.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l08_oatp1b1 import adp_c, atp_c, phosphate_c, tca, tca_in
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class SinusoidalReturn(Component):
    source = (
        "Borrow BSEP 7.9 U taurocholate midpoint, 1 U ATP scale and "
        "1/T turnover for equal-capacity comparison without assuming "
        "measured ABCA8 kinetics. Buffer protons and solvent."
    )
    pump: Stock = reads_amount(U)
    inside: Stock = reads_amount(U)
    blood: Stock = reads_amount(U)
    fuel: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    half = parameter(7.9 * U, within=(0.001, 1000))
    turnover = parameter(1 / T, nonnegative=True)
    export = cycle(
        rate=turnover * pump * inside / (half + inside) * fuel / (1 * U + fuel),
        per_cycle=[move(1, inside, blood), move(1, fuel, spent), form(1, pi)], publish_extent=True,
    )


active = cell.stock(cytosol, "sinusoidal_full_length_abca8", U)
parts: tuple[Component, ...] = (
    SinusoidalReturn(pump=active, inside=tca, blood=tca_in, fuel=atp_c, spent=adp_c, pi=phosphate_c),
    Access(pool=tca).named("cytosolic_taurocholate_access"),
    synthesis(active, 0 * U / T, source="Optional basolateral hepatocyte delivery."),
    degradation(active, 0.1 / T, source="Borrow OATP1B1 10 T residence."),
)
start: dict[Stock, Quantity] = {active: 0 * U}
