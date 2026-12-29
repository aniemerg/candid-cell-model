"""MAR04523. At fixed AGMO input and low NADH, compare BH4
recovery for PAH against NADPH demand for GSR. Count one pterin
and one NADP(H) in either direction. Use quinonoid BH2 specifically,
excluding the rearranged 7,8 form. Buffer protons.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l05_spr import bh4
from runs.contributions.l05_txnrd1 import nadph, nadp
from runs.contributions.l06_ldh4 import nadh
from runs.contributions.l07_pcbd1 import qdpr, oxidized
from runs.contributions.l09_turnover import Access


class AlternativePterinRecovery(Component):
    source = (
        "Human liver QDPR PMID 7317032, P09417 supports NADPH-dependent "
        "reduction. Use only NADH-free capacity of l07_pcbd1 with its "
        "1 U midpoint and 1/T ceiling. Assume equal nucleotide scales "
        "and fivefold weaker NADPH turnover. Human-GEM permits oxidation "
        "but physiological reverse rate is unknown, so leave its relative "
        "weight off until selected for a sensitivity comparison. Total "
        "hepatocyte 752000 copies (PMID 35579278) lack active fraction."
    )
    enzyme: Stock = reads_amount(U)
    preferred: Stock = reads_amount(U)
    quinone: Stock = reads_amount(U)
    tetra: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    acceptor: Stock = reads_amount(U)
    turnover = parameter(0.2 / T, nonnegative=True)
    reverse_weight = parameter(0, within=(0, 1))
    _sites = turnover * enzyme * (1 * U) / (1 * U + preferred)
    _scale = _sites / (1 * U + quinone + tetra) / (1 * U + donor + acceptor)
    recover = cycle(rate=_scale * quinone * donor,
                    per_cycle=[move(1, quinone, tetra), move(1, donor, acceptor)], publish_extent=True)
    oxidize = cycle(rate=reverse_weight * _scale * tetra * acceptor,
                    per_cycle=[move(1, tetra, quinone), move(1, acceptor, donor)], publish_extent=True)


route = AlternativePterinRecovery(enzyme=qdpr, preferred=nadh, quinone=oxidized, tetra=bh4,
                                  donor=nadph, acceptor=nadp)
parts: tuple[Component, ...] = (route, Access(pool=oxidized).named("quinonoid_bh2_access"))
start: dict[Stock, Quantity] = {}
