"""Human-GEM MAR03863. PMID 11566871 reports weak exchange
with cysteinesulfinate in reconstituted carriers. Select SLC25A13
and the reconstruction's aspartate counter-substrate. Assume both
monoanion forms exchange without net proton transfer. Keep the
glutamate/proton branch of l03_slc25a13 distinct.

Vary CDO1 supply at fixed matrix aspartate. Cytosolic CSAD and
GADL1 compete with matrix delivery. GOT2 can feed sulfite and
pyruvate while cytosolic aspartate supports charging. Track sulfur
in both sulfinate pools, downstream sulfite and taurine precursors.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l02_csad import substrate
from runs.contributions.l03_got2_sulfinate import amino
from runs.contributions.l03_slc25a13 import active, asp, aspartate
from runs.contributions.l09_turnover import Access


class SulfinateExchange(Component):
    source = (
        "Assume dilute symmetric exchange in equal effective volumes "
        "with rapid IMS access. Choose one tenth of citrin's unit-drive "
        "aspartate coefficient as an illustrative weak branch. "
        "Ignore carrier saturation over this interval."
    )
    active: Stock = reads_amount(U)
    sc: Stock = reads_amount(U)
    sm: Stock = reads_amount(U)
    ac: Stock = reads_amount(U)
    am: Stock = reads_amount(U)
    activity = parameter((0.01 * 80.3 / 24.7) / (U * U * T), nonnegative=True)
    entry = cycle(rate=activity * active * sc * am,
                  per_cycle=[move(1, sc, sm), move(1, am, ac)], publish_extent=True)
    reverse = cycle(rate=activity * active * sm * ac,
                    per_cycle=[move(1, sm, sc), move(1, ac, am)], publish_extent=True)


route = SulfinateExchange(active=active, sc=substrate, sm=amino, ac=asp, am=aspartate)
parts: tuple[Component, ...] = (route, Access(pool=amino).named("matrix_sulfinate_access"))
start: dict[Stock, Quantity] = {}
