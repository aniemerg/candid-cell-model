"""MAR04252 RHEA:30936. Compare NaAD production and PGM2 input
at raised NAPRT supply. NT5C3A returns one Pi per NaR, which PNP
can consume for one nicotinate and one ribose 1-P. A full salvage
loop exchanges PRPP for ribose 1-P and PPi without losing the base.
"""
from cellmodel import Component, Quantity, Stock, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l10_nak import phosphate_c
from runs.contributions.l10_nmnat1 import namn
from runs.contributions.l10_pnp_nar import nar
from runs.contributions.l11_nt5c3a import enzyme, cytosolic_cmp, route


class NicotinateRibosideSupply(Component):
    source = (
        "PMC4646395 Fig 4 and human cell data support CN-III hydrolysis "
        "mainly at elevated NaMN. Assume 5 mM within millimolar regime "
        "at 100 µM/U, rapid nuclear exchange as in NMNAT2, buffered "
        "water and Mg. Use capacity remaining after CMP at the existing "
        "0.8 U midpoint and 1/T maximum. Neglect CMP displacement for "
        "sub-saturating NaMN."
    )
    sites: Stock = reads_amount(U)
    competitor: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    nucleoside: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    midpoint = parameter(50 * U, within=(0.001, 1000))
    _free = sites * (0.8 * U) / (0.8 * U + competitor)
    release = cycle(rate=route.turnover * _free * substrate / (midpoint + substrate),
                    per_cycle=[move(1, substrate, nucleoside), form(1, pi)], publish_extent=True)


parts: tuple[Component, ...] = (
    NicotinateRibosideSupply(sites=enzyme, competitor=cytosolic_cmp, substrate=namn,
                             nucleoside=nar, pi=phosphate_c),
)
start: dict[Stock, Quantity] = {}
