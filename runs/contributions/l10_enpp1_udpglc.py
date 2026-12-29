"""MAR02021. Compare PPi release by ENPP1 at matched ATP with or
without extracellular UDP-glucose. Each occupied site sequesters one
nucleotide sugar until dissociation or formation of UMP for CD73 and
one glucose-1-phosphate. Keep the latter outside. No PPi from this arm.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l05_ump_outside import ump
from runs.contributions.l08_ankh import enpp1, atp
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class NucleotideSugarCleavage(Component):
    source = (
        "PMC2437904 extracellular UDP-glucose turnover, PMC2776140 NPP "
        "substrate range. Assume human ENPP1, buffered water and protons. "
        "Use ATP occupancy scale 0.020 U from l08_ankh, unmeasured UDP-Glc "
        "midpoint 0.1 U, 1/T release and cleavage, protected bound sites. "
        "Extracellular input only, no assumed direct cytosolic transport."
    )
    free: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    competitor: Stock = reads_amount(U)
    sugar: Stock = reads_amount(U)
    nucleotide: Stock = reads_amount(U)
    off = parameter(1 / T, nonnegative=True)
    turnover = parameter(1 / T, nonnegative=True)
    _open = free * (0.020 * U) / (0.020 * U + competitor)
    capture = cycle(rate=(off + turnover) * _open * substrate / (0.1 * U),
                    per_cycle=[move(1, free, held), spend(1, substrate)])
    release = cycle(rate=off * held, per_cycle=[move(1, held, free), form(1, substrate)])
    split = cycle(rate=turnover * held,
                  per_cycle=[move(1, held, free), form(1, sugar), form(1, nucleotide)], publish_extent=True)


udp_glucose, held, g1p = stocks = tuple(
    cell.stock(cytosol, name, U) for name in (
        "udp_glucose_outside", "surface_enpp1_udp_glucose", "glucose_1_phosphate_outside",
    )
)
route = NucleotideSugarCleavage(free=enpp1, held=held, substrate=udp_glucose,
                                 competitor=atp, sugar=g1p, nucleotide=ump)
parts: tuple[Component, ...] = (
    route, Access(pool=enpp1).named("enpp1_free_access"), Access(pool=held).named("enpp1_udpglc_access"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in stocks}
