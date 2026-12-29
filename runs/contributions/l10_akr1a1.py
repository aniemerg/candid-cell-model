"""Human-GEM MAR00453. Select NADP-linked human AKR1A1 P14550.

ALDOB cleavage of fructose 1-P supplies D-glyceraldehyde. Reducing
it competes with fructose reassembly and supplies glycerol kinase and
AQP3. Oxidation can return glycerol from lipolysis to condensation.
Preserve total free C3 molecules and NADP(H) with protons buffered.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l01_lipe import glycerol
from runs.contributions.l05_txnrd1 import nadph, nadp
from runs.contributions.l08_miox import akr, acid
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_aldob import glyceraldehyde


class TrioseExchange(Component):
    source = (
        "UniProt P14550. Reuse the l08_miox reductase at low glucuronate "
        "load. Assume unit occupancy scales and 1/T turnover, reducing "
        "available capacity with glucuronate and neglecting reciprocal "
        "competition at low triose input. Provisional tenfold bias toward "
        "reduction at equal inputs, no measured equilibrium."
    )
    enzyme: Stock = reads_amount(U)
    competitor: Stock = reads_amount(U)
    sugar: Stock = reads_amount(U)
    alcohol: Stock = reads_amount(U)
    reduced: Stock = reads_amount(U)
    oxidized: Stock = reads_amount(U)
    turnover = parameter(1 / T, nonnegative=True)
    reverse = parameter(0.1, nonnegative=True)
    _scale = turnover * enzyme / ((1 * U + sugar + alcohol + competitor)
                                  * (1 * U + reduced + oxidized))
    reduce = cycle(rate=_scale * sugar * reduced,
                   per_cycle=[move(1, sugar, alcohol), move(1, reduced, oxidized)], publish_extent=True)
    oxidize = cycle(rate=reverse * _scale * alcohol * oxidized,
                    per_cycle=[move(1, alcohol, sugar), move(1, oxidized, reduced)], publish_extent=True)


route = TrioseExchange(enzyme=akr, competitor=acid, sugar=glyceraldehyde,
                       alcohol=glycerol, reduced=nadph, oxidized=nadp).named("akr1a1_trioseexchange")
parts: tuple[Component, ...] = (route, Access(pool=glyceraldehyde).named("glyceraldehyde_access"))
start: dict[Stock, Quantity] = {}
