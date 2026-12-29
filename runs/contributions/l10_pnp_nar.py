"""MAR04662. Compare a finite intracellular NaR pulse to equal
nicotinate input at fixed PRPP. PNP first captures a free phosphate,
returning one nicotinate to NAPRT and one ribose 1-phosphate to PGM2.
The base and sugar separate before NAPRT uses a fresh PRPP ribose.
No spontaneous conversion from NMN or transport rate is assumed.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l01_pnp import active, ribose
from runs.contributions.l10_nak import phosphate_c
from runs.contributions.l10_naprt import nicotinate
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class NicotinateRelease(Component):
    source = (
        "PMC4646395 supports human cellular NaR availability. PMC2610512 "
        "mammalian PNP phosphorolysis, bovine NaR Km 900 µM borrowed "
        "at 100 µM/U. Assume free phosphate midpoint 1 U and 1/T "
        "saturated turnover on shared P00491 sites with low competing "
        "purines and low product. Buffer H+."
    )
    sites: Stock = reads_amount(U)
    nucleoside: Stock = reads_amount(U)
    base: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    sugar: Stock = reads_amount(U)
    turnover = parameter(1 / T, nonnegative=True)
    split = cycle(rate=turnover * sites * nucleoside / (9 * U + nucleoside) * pi / (1 * U + pi),
                  per_cycle=[move(1, nucleoside, base), move(1, pi, sugar)], publish_extent=True)


nar = cell.stock(cytosol, "nicotinic_acid_riboside", U)
route = NicotinateRelease(sites=active, nucleoside=nar, base=nicotinate, pi=phosphate_c, sugar=ribose)
parts: tuple[Component, ...] = (route,)
start: dict[Stock, Quantity] = {nar: 0 * U}
