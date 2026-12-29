"""R-HSA-4641350. Compare PIAS4 at matched mitotic TOP2A input.
Until editing, tagged dimers cannot enter RANBP2-SUMO1 targeting
or SRBD1 retention. Count one dimer and one paralog-specific tag
per held unit. UBC9 returns on transfer, mature SUMO on editing.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions import l10_sumo2 as two, l10_sumo3 as three
from runs.contributions.l08_hnrnpc import PoreSumoylation
from runs.contributions.l09_arf import free
from runs.contributions.l09_pias4 import active
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_senp import senp2
from runs.contributions.l10_top2a import dimer
from runs.nuclear_inventory import cell, nucleus


class PiasFourPause(PoreSumoylation):
    source = (
        "PMID 21079245 supports inhibitory PIASy-dependent SUMO2/3 "
        "marking in a vertebrate mitotic system. Assume complete pause "
        "after one mark per human dimer, exclusive of SUMO1 targeting. "
        "Borrow 1/(U² T) PIAS4 transfer and 0.5/(U T) editing. "
        "Assume SENP2 access and equal rates for the two paralogs."
    )


held2 = cell.stock(nucleus, "sumo2_inhibited_top2a", U)
held3 = cell.stock(nucleus, "sumo3_inhibited_top2a", U)
parts: tuple[Component, ...] = (
    PiasFourPause(ligase=active, protease=senp2, client=dimer, tagged=held2,
                  donor=two.charged, e2=free, sumo=two.mature).named("top2a_sumo2"),
    PiasFourPause(ligase=active, protease=senp2, client=dimer, tagged=held3,
                  donor=three.charged, e2=free, sumo=three.mature).named("top2a_sumo3"),
    Access(pool=three.charged).named("sumo3_ubc9_access"),
)
start: dict[Stock, Quantity] = {held2: 0 * U, held3: 0 * U}
