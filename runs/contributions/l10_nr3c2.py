"""Conditional epithelial alpha-ENaC replacement by ligand-active MR.

At equal aldosterone-bound MR input compare PIAS1 tagging against zero
transfer. Use limiting initial alpha with supplied beta and gamma, then
follow channel delivery and Na entry. Total MR includes SUMO1-marked
dimers, each retaining one tag. Count delivered alpha with surface and
retired channels. Unassembled alpha is stable over this pulse as in l05_enac.
"""
from cellmodel import Component, Flow, Quantity, Stock, T, U, control, cycle, move, parameter, reads_amount, reads_flow
from runs.contributions.l05_enac import alpha
from runs.contributions.l09_arf import charged, free
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_pias1 import pias1
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import synthesis


class MineralocorticoidResponse(Component):
    source = (
        "Reactome R-HSA-4341016. PMID 14500761 human MR reporter work "
        "supports SUMO-dependent PIAS1 repression at glucocorticoid response "
        "elements. PMID 11266509 reports aldosterone-responsive alpha-ENaC "
        "transcription with MR in HT-29 cells. Assume this context is "
        "SUMO-sensitive, with one effective SUMO1 per MR dimer halving "
        "induction until editing outside the pulse. Borrow PIAS1 transfer "
        "from l10_pias1. Assume rapid occupancy with 1 U midpoint."
    )
    receptor: Stock = reads_amount(U)
    tagged: Stock = reads_amount(U)
    enzyme: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    delivery: Flow = reads_flow(U / T)
    activity = parameter(1 / (U * U * T), nonnegative=True)
    residual = parameter(0.5, within=(0, 1))
    modify = cycle(rate=activity * enzyme * receptor * donor,
                   per_cycle=[move(1, receptor, tagged), move(1, donor, spent)],
                   publish_extent=True)
    induction = control(target=delivery,
                        replace=delivery.baseline * (receptor + residual * tagged)
                        / (1 * U + receptor + tagged))


mr = cell.stock(nucleus, "aldosterone_nr3c2_dimers", U)
marked = cell.stock(nucleus, "sumo1_aldosterone_nr3c2_dimers", U)
supply = synthesis(alpha, 0.1 * U / T, source="Maximal induced delivery offsets 1 U channel loss per 10 T.")
response = MineralocorticoidResponse(receptor=mr, tagged=marked, enzyme=pias1,
                                     donor=charged, spent=free, delivery=supply.produce)
# PIAS1 tagging here and dimer release in l08_nr3c2_ligand both draw on mr.
parts: tuple[Component, ...] = (supply, response, Access(pool=mr).named("nr3c2_dimer_access"))
start: dict[Stock, Quantity] = {mr: 0 * U, marked: 0 * U}
