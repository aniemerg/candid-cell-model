"""Human-GEM 2.2.0 MAR01386, Q7Z2H8 RHEA:28902. Reuse
lysosomal PAT1, its existing turnover and its local cytosolic proton
counterpool. At matched acid partition vary luminal proline. Follow
cytosolic GART substrate and ATP-dependent acid recovery. Count free
glycine on both sides plus downstream products. Every net outward
glycine moves one proton from acid to displaced. Reverse transport
requires both glycine and displaced acid.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l05_shmt1 import glycine
from runs.contributions.l06_pat1 import carrier, lumen as proline
from runs.contributions.l08_zinc import lysosome, acid, displaced
from runs.contributions.l09_turnover import Access
from runs.nuclear_inventory import cell


class GlycinePassage(Component):
    source = (
        "Borrow l06_pat1 proton-amino acid product midpoint 1 U² "
        "and turnover ceiling 1/T. Give proline first access and "
        "use the remaining fraction for symmetric glycine exchange. "
        "Assume equal effective volumes and zero voltage."
    )
    active: Stock = reads_amount(U)
    pro: Stock = reads_amount(U)
    lum: Stock = reads_amount(U)
    cyt: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    returned: Stock = reads_amount(U)
    turnover = parameter(1 / T, nonnegative=True)
    _available = active / (1 + pro * donor / (1 * U * U))
    _rate = turnover * _available / (1 * U * U + donor * lum + returned * cyt)
    release = cycle(rate=_rate * donor * lum,
                    per_cycle=[move(1, lum, cyt), move(1, donor, returned)], publish_extent=True)
    uptake = cycle(rate=_rate * returned * cyt,
                   per_cycle=[move(1, cyt, lum), move(1, returned, donor)], publish_extent=True)


lumen = cell.stock(lysosome, "glycine", U)
route = GlycinePassage(active=carrier, pro=proline, lum=lumen, cyt=glycine,
                       donor=acid, returned=displaced)
parts: tuple[Component, ...] = (route, Access(pool=displaced).named("lysosomal_displaced_acid_access"))
start: dict[Stock, Quantity] = {lumen: 0 * U}
