"""PMID 34782749, human RPE1. PCM1 recruits TPGS1, required for
satellite localization of CSTPP1 and LRRC49. Model recruitment
of the preassembled TPGS2-bearing pair before TTLL1 capture as
an optional ordering. No direct PCM1:CSTPP1 contact inferred.

Compare PCM1 availability for C2CD3 and TTLL1-dependent tubulin
modification at matched scaffold supply with delayed complement.
One dock holds one PCM1 site, TPGS1 and three regulatory chains.
Completion adds four chains and releases the site, retaining
all eight partners in existing enzyme until its turnover.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l01_ska2 import SkaPairing
from runs.contributions.l09_turnover import Access
from runs.contributions.l12_c2cd3_capture import slots
from runs.contributions.l12_tpgs1 import bound, rest
from runs.contributions.l12_tpgs2 import captured
from runs.contributions.l12_ttll1 import enzyme
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class SatelliteRecruitment(SkaPairing):
    source = "Borrow TPGS1 association 1/(U T) and residence 2 T."


class LocalCompletion(Component):
    source = "Assume 1 T commitment at 1 U complement as in bulk assembly."
    dock: Stock = reads_amount(U)
    complement: Stock = reads_amount(U)
    holo: Stock = reads_amount(U)
    site: Stock = reads_amount(U)
    on = parameter(1 / (U * T), nonnegative=True)
    assemble = cycle(rate=on * dock * complement, publish_extent=True,
                     per_cycle=[spend(1, dock), spend(1, complement),
                                form(1, holo), form(1, site)])


occupied = cell.stock(cytosol, "pcm1_tpgs1_tpgs2_cstpp1_lrrc49", U)
parts: tuple[Component, ...] = (
    SatelliteRecruitment(first=bound, second=captured, pair=occupied),
    LocalCompletion(dock=occupied, complement=rest, holo=enzyme, site=slots),
    Access(pool=occupied).named("pcm1_cstpp1_access"),
    Access(pool=rest).named("tpgs1_complement_access"),
)
start: dict[Stock, Quantity] = {occupied: 0 * U}
