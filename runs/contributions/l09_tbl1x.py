"""O60907. Perissi et al., Mol Cell (PMC2364611), CtBP dismissal
at estrogen-responsive promoters in MCF7 and protein stabilization
in U2OS/293 upon TBL1 depletion. Represent the exchangeable cohort
by free nuclear CtBP1 as an illustrative paralog. No direct eviction
from CDH1 is inferred. Depletion limits subsequent ZEB1 recruitment.
Count docked, tagged, processing and peptide units with other CtBP1.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l07_ctbp import ctbp1
from runs.contributions.l09_erad import Delivery
from runs.contributions.l09_fem1a import Recognition
from runs.contributions.l09_spop import nuclear_donor, nuclear_slots
from runs.contributions.l09_turnover import Access, Process
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import synthesis, degradation


class Exchange(Recognition):
    source = (
        "PMID 14980219. TBL1X is the adaptor, with associated tagging "
        "machinery implicit per active unit. Borrow FEM1A encounter and "
        "commitment 1/(U T), escape 0.5/T, one donor package per CtBP."
    )


active, docked, tagged, processing, products = (
    cell.stock(nucleus, name, U) for name in (
        "tbl1x_exchange_units", "tbl1x_ctbp1", "tbl1x_tagged_ctbp1",
        "proteasome_ctbp1", "ctbp1_peptide_equivalents",
    )
)
parts: tuple[Component, ...] = (
    synthesis(active, 0 * U / T, source="Optional pulse of exchange-competent nuclear TBL1X units."),
    degradation(active, 0.1 / T, source="Assume 10 T idle lifetime as for CtBP1."),
    Exchange(free=active, client=ctbp1, complexed=docked, donor=nuclear_donor,
             tagged=tagged).named("tbl1x_exchange"),
    Delivery(extracted=tagged, available=nuclear_slots, occupied=processing).named("deliver_ctbp1"),
    Process(bound=processing, free=nuclear_slots, products=products).named("process_ctbp1"),
    Access(pool=active).named("tbl1x_access"),
    Access(pool=docked).named("tbl1x_ctbp1_access"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (active, docked, tagged, processing, products)}
