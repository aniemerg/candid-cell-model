"""P20073. doi:10.1038/s41598-019-43143-4 identifies ANXA7
and ALG-2 (PDCD6) in recruitment of ALIX to membrane repair
sites in cultured human cells. Transfer recruitment alone to an
optional normal maintenance pulse. Assume prior calcium loading
and membrane localization. Stop before ESCRT-III recruitment.
Compare endosomal syndecan sorting at equal available PDCD6IP.
Hepatocyte 252.744 and 274.59 h (PMID 29449567) cannot set site
occupancy or convert repair-associated residence into T.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l09_turnover import Access
from runs.contributions.l12_sdc1_mvb import alix
from runs.contributions.l12_tgfb1i1 import InhibitorBinding
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class RepairRecruitment(InhibitorBinding):
    source = (
        "One membrane-bound ANXA7 patch and one calcium-competent "
        "PDCD6 docking unit recruit one ALIX. Oligomer sizes "
        "unresolved. Assume sequential binding at 1/(U T) and "
        "release at 0.5/T as for syntenin sorting."
    )


site, adaptor, pair, held = states = tuple(
    cell.stock(cytosol, name, U) for name in (
        "membrane_anxa7_patch", "calcium_ready_pdcd6", "anxa7_pdcd6", "anxa7_pdcd6_alix",
    )
)
parts: tuple[Component, ...] = (
    RepairRecruitment(inhibitor=site, partner=adaptor, bound=pair).named("anxa7_pdcd6_capture"),
    RepairRecruitment(inhibitor=pair, partner=alix, bound=held).named("anxa7_alix_capture"),
    Access(pool=pair).named("anxa7_pdcd6_access"),
    Access(pool=alix).named("pdcd6ip_access"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
