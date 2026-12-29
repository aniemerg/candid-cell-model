"""EID1 may prolong SHP retention of LRH-1 in the hepatic cohort.

Q9Y6B2, PMID 11964378 and PMC3896210 support binding of EID1
to SHP and a corepressor role. Assume one EID1 contact remains
accessible on the unmodified LRH-1:SHP pair, free or at ARNTL.
Do not extend to the T55-phosphorylated state. Assume EID1 must
dissociate before SHP release. The kinetic effect and recruitment
at ARNTL are hypotheses. No separate global p300 effect inferred.

At equal FXR-induced SHP compare EID1 pulses. Follow LRH-1 available
for CYP7A1, ARNTL message and BMAL1 delivery. Each EID1 encounter
retains one SHP and one LRH-1, only promoter-bound units retain
a locus. No change in the output of an already silent state.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs import protein_turnover as pt
from runs.contributions.l07_hmgn3 import NucleosomeContact
from runs.contributions.l07_nr0b2_arntl import silent
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.contributions.l10_fxr import pair
from runs.nuclear_inventory import cell, nucleus


class EidOneBinding(NucleosomeContact):
    source = "PMC3896210. Assume matched 1/(U T) encounters and 2 T residence in both states."


eid, held, blocked = (
    cell.stock(nucleus, k, U) for k in ("free_eid1", "lrh1_shp_eid1", "arntl_lrh1_shp_eid1")
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (eid, held, blocked)}
parts: tuple[Component, ...] = (
    pt.synthesis(eid, 0 * U / T, source="Optional nuclear EID1 pulse."),
    pt.degradation(eid, 0.1 / T, source="Borrow free SHP 10 T lifetime."),
    EidOneBinding(reader=eid, free=pair, bound=held).named("eid1_lrh1_shp"),
    EidOneBinding(reader=eid, free=silent, bound=blocked).named("eid1_arntl_shp"),
    *(RemodelerAccess(pool=s).named(f"eid1_access_{i}") for i, s in enumerate((eid, pair, silent))),
)
