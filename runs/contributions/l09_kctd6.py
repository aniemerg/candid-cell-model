"""Q8NC69, PMID 21472142. Select the KCASH3/KCASH1
heteromer-dependent route to HDAC1 ubiquitination from cell
interaction assays. Restrict to a nuclear-accessible cohort.
Represent each subunit type by its contribution to one competent
oligomer. Do not assign copy numbers or infer a KCTD6 homomer
activity. Compare SUMO engagement and KCTD21 competition while
tracking shared HDAC1 tags through the same proteasome path.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l09_kctd21 import hdac, tagged, nuclear_donor, core_n, Assembly
from runs.contributions.l09_btrc import PerRecognition
from runs.contributions.l09_turnover import Access
from runs.contributions.l12_tgfb1i1 import InhibitorBinding
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import synthesis, degradation


class KcashPair(InhibitorBinding):
    source = (
        "Assume 1 T encounter at unit input and 2 T residence "
        "before capture by one paired CRL3 allocation unit."
    )


class KcashTag(PerRecognition):
    source = (
        "Borrow KCTD21 eligibility and rates for free nuclear HDAC1. "
        "One client per heteromer set and one precharged package "
        "per commitment in 1 T at unit donor. Protect occupied ligase."
    )


six, eleven, pair, active, held = (
    cell.stock(nucleus, name, U) for name in (
        "kctd6_sets", "kctd11_sets", "kctd6_kctd11", "crl3_kctd6_kctd11", "kcash3_kcash1_hdac1",
    )
)
parts: tuple[Component, ...] = (
    KcashPair(inhibitor=six, partner=eleven, bound=pair),
    Assembly(core=core_n, adaptor=pair, active=active).named("assemble_kctd6_kctd11"),
    KcashTag(ligase=active, client=hdac, bound=held, package=nuclear_donor, tagged=tagged),
    *(Access(pool=s).named("kcash3_" + label + "_access") for s, label in (
        (pair, "pair"), (active, "active"), (held, "client"),
    )),
    *(synthesis(s, 0 * U / T, source="Optional nuclear KCASH input.") for s in (six, eleven)),
    degradation(active, 0.1 / T, source="Borrow KCTD21 10 T assembled lifetime."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (six, eleven, pair, active, held)}
