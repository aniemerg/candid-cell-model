"""Human-GEM 2.2.0 MAR01386, Q7Z2H8 RHEA:28902. Reuse
lysosomal PAT1, its existing turnover and its local cytosolic proton
counterpool. At matched acid partition vary luminal proline. Follow
cytosolic GART substrate and ATP-dependent acid recovery. Count free
glycine on both sides plus downstream products. Every net outward
glycine moves one proton from acid to displaced. Reverse transport
requires both glycine and displaced acid.

MAR08688 RHEA:28906. Boll et al. (2002) PAT1 oocyte transport
supports D-alanine access. Transfer that specificity to the lysosomal
cohort and assume glycine-like occupancy. Compare peroxisomal DAO
supply after cytosolic D-alanine loading with different displaced
acid. Track one proton per D-alanine alongside glycine and proline,
keeping D-alanine distinct from the L and beta pools.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l05_shmt1 import glycine
from runs.contributions.l06_pat1 import carrier, lumen as proline
from runs.contributions.l08_asc1_ser import d_in
from runs.contributions.l08_zinc import lysosome, acid, displaced
from runs.contributions.l09_turnover import Access
from runs.nuclear_inventory import cell


class GlycinePassage(Component):
    source = (
        "Borrow l06_pat1 proton-amino acid product midpoint 1 U² "
        "and turnover ceiling 1/T. Give proline first access and "
        "use the remaining fraction for glycine and D-alanine. "
        "Assume equal effective volumes and zero voltage."
    )
    active: Stock = reads_amount(U)
    pro: Stock = reads_amount(U)
    lum: Stock = reads_amount(U)
    cyt: Stock = reads_amount(U)
    dl: Stock = reads_amount(U)
    dc: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    returned: Stock = reads_amount(U)
    turnover = parameter(1 / T, nonnegative=True)
    _available = active / (1 + pro * donor / (1 * U * U))
    _rate = turnover * _available / (1 * U * U + donor * (lum + dl) + returned * (cyt + dc))
    d_release = cycle(rate=_rate * donor * dl,
                      per_cycle=[move(1, dl, dc), move(1, donor, returned)], publish_extent=True)
    d_uptake = cycle(rate=_rate * returned * dc,
                     per_cycle=[move(1, dc, dl), move(1, returned, donor)], publish_extent=True)
    release = cycle(rate=_rate * donor * lum,
                    per_cycle=[move(1, lum, cyt), move(1, donor, returned)], publish_extent=True)
    uptake = cycle(rate=_rate * returned * cyt,
                   per_cycle=[move(1, cyt, lum), move(1, returned, donor)], publish_extent=True)


d_lumen = cell.stock(lysosome, "d_alanine", U)
lumen = cell.stock(lysosome, "glycine", U)
route = GlycinePassage(active=carrier, pro=proline, lum=lumen, cyt=glycine,
                       donor=acid, returned=displaced, dl=d_lumen, dc=d_in)
parts: tuple[Component, ...] = (route, Access(pool=displaced).named("lysosomal_displaced_acid_access"))
start: dict[Stock, Quantity] = {lumen: 0 * U, d_lumen: 0 * U}
