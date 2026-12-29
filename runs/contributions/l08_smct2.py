"""Human SLC5A12 Q1EHB4 RHEA:75791, low affinity proximal
tubule uptake (PMID 17692818). At equal filtered lactate, compare
MCT1 efflux and pump demand with and without an apical SMCT2 pulse.
Count one Na per lactate in either direction. Keep filtrate separate
from both the basolateral bath and the downstream TAL lumen.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l06_ldh4 import lactate
from runs.contributions.l10_nak import sodium_in
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class SodiumLactate(Component):
    source = (
        "Assume equal volumes, random independent binding on each face "
        "and symmetric turnover at 1/T. Choose weak lactate binding "
        "(10 U) relative to a unit pulse and sodium midpoint 3 U at "
        "the shared initial cytosolic amount. No voltage factor for 1:1."
    )
    active: Stock = reads_amount(U)
    na_o: Stock = reads_amount(U)
    na_i: Stock = reads_amount(U)
    lac_o: Stock = reads_amount(U)
    lac_i: Stock = reads_amount(U)
    kn = parameter(3 * U, within=(0.001, 1000))
    kl = parameter(10 * U, within=(0.001, 1000))
    turnover = parameter(1 / T, nonnegative=True)
    _capacity = turnover * active / (
        (kn + na_o) * (kl + lac_o) + (kn + na_i) * (kl + lac_i)
    )
    uptake = cycle(rate=_capacity * na_o * lac_o,
                   per_cycle=[move(1, na_o, na_i), move(1, lac_o, lac_i)], publish_extent=True)
    release = cycle(rate=_capacity * na_i * lac_i,
                    per_cycle=[move(1, na_i, na_o), move(1, lac_i, lac_o)], publish_extent=True)


active = cell.stock(cytosol, "apical_slc5a12", U)
na = cell.stock(cytosol, "proximal_filtrate_sodium", U)
filtered = cell.stock(cytosol, "proximal_filtrate_lactate", U)
route = SodiumLactate(active=active, na_o=na, na_i=sodium_in, lac_o=filtered, lac_i=lactate)
parts: tuple[Component, ...] = (
    route,
    synthesis(active, 0 * U / T, source="Optional proximal tubule delivery only."),
    degradation(active, 0.05 / T, source="Borrow 20 T SMCT1 surface lifetime."),
)
start: dict[Stock, Quantity] = {active: 0 * U, na: 0 * U, filtered: 0 * U}
