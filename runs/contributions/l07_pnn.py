"""Pinin can limit CtBP1-dependent repression at CDH1.

R-HSA-9768511 and PMID 15542832. Human cell reporter and interaction
data link PNN binding to relief of CtBP repression. Test sequestration
as one possible mechanism. Assume one nuclear PNN per competent CtBP1
unit and exclusion of ZEB1 while held. Do not infer eviction, a splicing
effect or equal action on CtBP2. The remaining CtBP2 branch can still
maintain promoter repression in a PNN-positive epithelial pulse.

Count complexed CtBP1 alongside both soluble and promoter-associated
ZEB1 complexes. Less available CtBP1 reduces capture in both routes.
Only the existing transcription modules make CDH1 RNA.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l07_ctbp import CtBPContact, ctbp1
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation, synthesis


class PininContact(CtBPContact):
    source = "PMC529029. Borrow ZEB1 association 1/(U T) and 2 T residence to isolate partner supply."


pnn = cell.stock(nucleus, "nuclear_pinin", U)
held = cell.stock(nucleus, "pinin_ctbp1", U)
parts: tuple[Component, ...] = (
    PininContact(reader=pnn, free=ctbp1, bound=held),
    RemodelerAccess(pool=pnn).named("free_pinin_access"),
    synthesis(pnn, 0 * U / T, source="Optional epithelial nuclear PNN pulse."),
    degradation(pnn, 0.1 / T, source="Borrow free CtBP1 10 T lifetime."),
)
start: dict[Stock, Quantity] = {pnn: 0 * U, held: 0 * U}
