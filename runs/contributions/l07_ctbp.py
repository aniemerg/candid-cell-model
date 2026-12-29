"""Alternative CtBP contacts on the ZEB1-bound CDH1 promoter.

R-HSA-9768477, PMID 12700765, PMID 20418909. Resolve recruitment
through bound ZEB1, leaving its CtBP-independent BRG1 route intact.
No obligatory CtBP for ZEB2 (PMID 12714599). Represent each paralog
as a preassembled recruitment-competent nuclear unit. Internal subunit
counts and nucleotide occupancy are unresolved. Assume a single
cofactor contact per ZEB1 footprint, excluding simultaneous BRG1.

Compare 0 and 0.5 U of either unit at fixed nuclear ZEB1. Both contacts
must clear before ZEB1 release. Track effective residence, BRG1 remaining
for opening, basal CDH1 transcript and subsequent cadherin translation.
Each retained state counts once in both promoter and ZEB1 inventories
and reserves one corresponding CtBP unit. No additional transcript sink.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs import protein_turnover as pt
from runs.contributions.l07_hmgn3 import NucleosomeContact
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.contributions.l07_zeb1 import bound
from runs.nuclear_inventory import cell, nucleus


class CtBPContact(NucleosomeContact):
    source = "R-HSA-9768477. Borrow BRG1 capture 1/(U T) and release 0.5/T for both paralogs."


ctbp1 = cell.stock(nucleus, "competent_nuclear_ctbp1", U)
ctbp2 = cell.stock(nucleus, "competent_nuclear_ctbp2", U)
one = cell.stock(nucleus, "cdh1_zeb1_ctbp1", U)
two = cell.stock(nucleus, "cdh1_zeb1_ctbp2", U)
start: dict[Stock, Quantity] = {s: 0 * U for s in (ctbp1, ctbp2, one, two)}
parts: tuple[Component, ...] = tuple(
    part for i, factor, retained in ((1, ctbp1, one), (2, ctbp2, two))
    for part in (
        CtBPContact(reader=factor, free=bound, bound=retained).named(f"cdh1_ctbp{i}"),
        RemodelerAccess(pool=factor).named(f"free_ctbp{i}_access"),
        pt.synthesis(factor, 0 * U / T, source="Conditional nuclear CtBP pulse."),
        pt.degradation(factor, 0.1 / T, source="Borrow ZEB1 free 10 T lifetime and bound protection."),
    )
)
