"""Human DHRS9 Q9BPW9 GO:0047044 and GO:0005789. Assume cytosolic
cofactor access at the ER. LIPID MAPS LMP000071 (human DHRS9 enzyme
kinetics) reports apparent Km in micromolar of 7.5 for androstanediol,
12 for dihydrotestosterone, 72 for NAD+ and 9 for NADH. Retain these
ratios using a hypothetical common 100 micromolar per U in this module.
No global concentration calibration. Supply a steroid pulse explicitly.

Approximate reversible saturation with a common denominator excluding
simultaneous forward and reverse pairs. Assume equal maximum turnovers
of 0.1/T to resolve a 0.1 U pulse over several T. This does not specify
a measured equilibrium. Buffer protons and omit other substrates."""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis
from runs.contributions.l06_ldh4 import nad, nadh


class SteroidExchange(Component):
    source = __doc__
    active: Stock = reads_amount(U)
    diol: Stock = reads_amount(U)
    dht: Stock = reads_amount(U)
    nad: Stock = reads_amount(U)
    nadh: Stock = reads_amount(U)
    forward = parameter(0.1 / T, nonnegative=True)
    backward = parameter(0.1 / T, nonnegative=True)
    _f = diol / (0.075 * U) * nad / (0.72 * U)
    _r = dht / (0.12 * U) * nadh / (0.09 * U)
    _sites = 1 + _f + _r + diol / (0.075 * U) + dht / (0.12 * U) + nad / (0.72 * U) + nadh / (0.09 * U)
    oxidize = cycle(
        rate=forward * active * _f / _sites,
        per_cycle=[spend(1, diol), spend(1, nad), form(1, dht), form(1, nadh)],
        publish_extent=True,
    )
    reduce = cycle(
        rate=backward * active * _r / _sites,
        per_cycle=[spend(1, dht), spend(1, nadh), form(1, diol), form(1, nad)],
        publish_extent=True,
    )


active = cell.stock(cytosol, "er_dhrs9", U)
diol = cell.stock(cytosol, "androstanediol_3alpha_17beta", U)
dht = cell.stock(cytosol, "dihydrotestosterone", U)
reaction = SteroidExchange(
    active=active,
    diol=diol,
    dht=dht,
    nad=nad,
    nadh=nadh,
)
parts: tuple[Component, ...] = (reaction, *(
    process for enzyme in (active,) for process in (
        synthesis(enzyme, 0.1 * U / T, source="Assume balanced supply at 1 U active enzyme."),
        degradation(enzyme, 0.1 / T, source="Assume slow loss with 10 T mean lifetime."),
    )
))
start: dict[Stock, Quantity] = {
    active: 1 * U,
    diol: 0 * U,
    dht: 0 * U,
}
