"""Retain ESR1 on TFF1 during ZNF366 and CTBP1 repression.

Q8N895, PMID 17085477. Human cell pS2 protein decreased without
loss of receptor promoter recruitment. CTBP association and reporter
repression support a corepressor route. Assume a preformed pair masks
one already bound ESR1 dimer until release. This order and exclusion
of p300 capture are hypotheses. Keep HDAC partners permissive, without
assigning a particular local acetylation change.

At fixed active ESR1 and CTBP1 vary ZNF366. Follow p300 recruitment,
TFF1 RNA and CTBP1 available for LCoR or ZEB1. Count masked sites in
both ESR1 and TFF1 balances. Each free or recruited pair holds one
ZNF366 and one CTBP1 unit. Preserve the original refractory cycle.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs import protein_turnover as pt
from runs.contributions.l04_esr1 import bound
from runs.contributions.l07_ctbp import CtBPContact, ctbp1
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.nuclear_inventory import cell, nucleus


class Znf366Contact(CtBPContact):
    source = "PMID 17085477. Use LCoR-CTBP1 1/(U T) capture and 2 T residence for both contacts."


factor, pair, silent = (
    cell.stock(nucleus, k, U) for k in ("free_znf366", "znf366_ctbp1", "tff1_esr1_znf366_ctbp1")
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (factor, pair, silent)}
parts: tuple[Component, ...] = (
    pt.synthesis(factor, 0 * U / T, source="Optional nuclear ZNF366 input."),
    pt.degradation(factor, 0.1 / T, source="Assume 10 T free lifetime."),
    Znf366Contact(reader=ctbp1, free=factor, bound=pair).named("znf366_ctbp1_capture"),
    Znf366Contact(reader=pair, free=bound, bound=silent).named("znf366_tff1_mask"),
    *(RemodelerAccess(pool=x).named(f"znf366_access_{i}") for i, x in enumerate((factor, pair))),
)
