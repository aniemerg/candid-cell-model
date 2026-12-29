"""R-HSA-9761065, PMID 29642003. Conditional lung fibroblast CDH11 repression.

Borrow promoter binding and response direction from mouse. Assume FOXF1
occupancy excludes productive ZEB2-Sp1 occupancy on a single effective
promoter, without claiming the binding motifs overlap. An associated
H3K27me3 signal does not identify a recruited enzyme here.

Compare fixed CDH11 promoter weight and ZEB2-Sp1 competence with and
without a free FOXF1 input. A held template does not supply nascent RNA
to U2 or either splice branch. Count each occupied state once toward
total template and each repressed state once toward FOXF1.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs import accessibility as ac
from runs.contributions.l07_cdh11 import CadherinPair, vacant
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation, synthesis


class Foxf1Binding(CadherinPair):
    source = "Assume one FOXF1, CDH11 accessible-site encounter at 1/(U T), 2 T residence."


foxf1 = cell.stock(nucleus, "free_foxf1", U)
blocked = cell.stock(nucleus, "cdh11_foxf1", U)
parts: tuple[Component, ...] = (
    synthesis(foxf1, 0 * U / T, source="Conditional nuclear FOXF1 input."),
    degradation(foxf1, 0.1 / T, source="Borrow free ZEB2 10 T lifetime."),
    RemodelerAccess(pool=foxf1).named("free_foxf1_access"),
    RemodelerAccess(pool=vacant).named("cdh11_vacant_access"),
    Foxf1Binding(free=foxf1, vacant=vacant, bound=blocked, opened=ac.opened, closed=ac.closed),
)
start: dict[Stock, Quantity] = {foxf1: 0 * U, blocked: 0 * U}
