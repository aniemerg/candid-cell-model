"""Replace the SS18-containing progenitor complement at neuronal exit.

R-HSA-9934023 and PMID 23785148 (human fibroblast-derived neurons
and mouse differentiation) support replacement of SS18 by SS18L1
(CREST). PMC2921580 supports ACTL6A and BAF45a exchange. Select
ARID1B, SMARCA2 and neuronal DPF1. Assume the input npBAF pool
has that ARID1B background. No developmental timing inferred.

Collapse exchange into one effective event requiring free ACTL6B
and a supplied CREST-DPF1 partner set. One SMARCA2 and the retained
scaffold pass directly between complexes. Count released PHF10-SS18
as displaced partners only, without duplicating the retained scaffold.
The resulting nBAF can remodel and dissociate through l07_nbaf, leaving
its neuronal complement intact. Free ACTL6B then limits PBAF capture.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l07_nbaf import actl6b, nbaf
from runs.contributions.l07_npbaf import actl6a, npbaf
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.nuclear_inventory import cell, nucleus


class NeuronalExchange(Component):
    source = (
        "PMID 23785148. Assume forward handoff at mitotic exit on the "
        "nBAF 1 T unit-partner scale. No ATP hydrolysis until remodeling."
    )
    progenitor: Stock = reads_amount(U)
    neuronal: Stock = reads_amount(U)
    crest: Stock = reads_amount(U)
    displaced: Stock = reads_amount(U)
    old: Stock = reads_amount(U)
    new: Stock = reads_amount(U)
    k = parameter(1 / (U * U * T), nonnegative=True)
    exchange = cycle(rate=k * progenitor * new * crest,
                     per_cycle=[move(1, progenitor, neuronal), spend(1, new), form(1, old),
                                spend(1, crest), form(1, displaced)], publish_extent=True)


crest = cell.stock(nucleus, "neuronal_ss18l1_dpf1_sets", U)
displaced = cell.stock(nucleus, "released_ss18_phf10_sets", U)
parts: tuple[Component, ...] = (
    NeuronalExchange(progenitor=npbaf, neuronal=nbaf, crest=crest, displaced=displaced,
                     old=actl6a, new=actl6b),
    RemodelerAccess(pool=npbaf).named("npbaf_exchange_access"),
)
start: dict[Stock, Quantity] = {crest: 0 * U, displaced: 0 * U}
