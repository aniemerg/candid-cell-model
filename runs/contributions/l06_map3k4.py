"""Compare p38 renewal with primed JNK conversion at fixed MTK1.
Use the perinuclear cytosolic activated cohort. Upstream activation
and MKK3 are outside this comparison. Both MAP2Ks retain two marks.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l10_map3k3 import six, mkk6
from runs.contributions.l11_lzk import resting, active
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class Mtk1Competition(Component):
    source = (
        "Q9Y6R4, PMID 9305639 human MTK1 kinase assays support MKK6 "
        "and SEK1/MKK4 activation. Count competent catalytic sites after "
        "dimer activation (PMC1899887). Borrow l10_map3k3 equal 1 U "
        "competition and 0.5/T paired completion at unit ATP and "
        "saturating MAP2K. Neither downstream kinase is supplied here."
    )
    kinase: Stock = reads_amount(U)
    four: Stock = reads_amount(U)
    six: Stock = reads_amount(U)
    active_four: Stock = reads_amount(U)
    active_six: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    transfer = parameter(0.5 / (U*T), nonnegative=True)
    _rate = transfer * kinase * atp / (1 * U + four + six)
    activate_four = cycle(rate=_rate * four,
                          per_cycle=[move(1, four, active_four), move(2, atp, adp)], publish_extent=True)
    activate_six = cycle(rate=_rate * six,
                         per_cycle=[move(1, six, active_six), move(2, atp, adp)], publish_extent=True)


kinase = cell.stock(cytosol, "perinuclear_active_mtk1_sites", U)
parts: tuple[Component, ...] = (
    synthesis(kinase, 0 * U/T, source="Optional activated MTK1 delivery."),
    degradation(kinase, 0.1/T, source="Borrow MEKK3 mean active lifetime of 10 T."),
    Access(pool=six).named("resting_mkk6_access"),
    Mtk1Competition(kinase=kinase, four=resting, six=six, active_four=active, active_six=mkk6,
                    atp=atp_c, adp=adp_c),
)
start: dict[Stock, Quantity] = {kinase: 0 * U}
