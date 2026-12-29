"""Resolve loop methylation between TRMT5 and TYW1 in a tRNA-Phe cohort.

R-HSA-9024159. Human FTSJ1–THADA structure doi:10.1038/s42003-025-08278-3
supports C32 recognition. PMID 32558197 supports FTSJ1–WDR6 methylation
at G34 after m1G37 and enhancement of later wybutosine maturation.
Choose C32 first for this cohort without claiming universal ordering.
Treat each partner-bound enzyme as a separate assembled population.

For explicit ordering set l05_tyw1.reaction.activity to zero to omit
the generic bypass. Supply the TRMT5 precursor and compare C32 activity
on/off at matched WDR6, pyruvate and SAM. Count one SAH per loop mark
and measure TYW1 extent separately from these transfers. Both TYW1
routes use the same enzyme and end in the existing TYW2 substrate.
"""

from cellmodel import Component, Quantity, Stock, T, U, parameter, proportional, reads_amount, share
from runs.contributions import l05_tyw1 as ring
from runs.contributions.l04_prmt5 import SmTransfer
from runs.contributions.l07_kmt2a import sah, sam
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class LoopMethylation(SmTransfer):
    source = (
        "Assume rapid SAM exchange with nucleus. Borrow the TYW1 "
        "1/T effective hazard at unit assembled enzyme and 4 U SAM."
    )


class LoopAccess(Component):
    source = "Allow two departures per pool per T if both routes are present."
    precursor: Stock = reads_amount(U)
    ceiling = parameter(2 / T, nonnegative=True)
    access = share(precursor, capacity=ceiling * precursor, grant=proportional)


thada = cell.stock(cytosol, "active_ftsj1_thada", U)
wdr6 = cell.stock(cytosol, "active_ftsj1_wdr6", U)
cm = cell.stock(cytosol, "trna_phe_cm32_m1g37", U)
double = cell.stock(cytosol, "trna_phe_cm32_gm34_m1g37", U)
allocation = LoopAccess(precursor=ring.substrate)
first = LoopMethylation(enzyme=thada, substrate=ring.substrate, product=cm, donor=sam, spent=sah).named("ftsj1_c32")
second = LoopMethylation(enzyme=wdr6, substrate=cm, product=double, donor=sam, spent=sah).named("ftsj1_g34")
close = ring.WyosineRing(active=ring.active, substrate=double, met=ring.met, deoxy=ring.deoxy,
                         sam=sam, pyruvate=ring.pyruvate, gas=ring.gas, early=ring.early).named("tyw1_after_ftsj1")
parts: tuple[Component, ...] = (allocation, first, second, close, *(
    part for enzyme in (thada, wdr6) for part in (
        synthesis(enzyme, 0.1 * U / T, source="Assume steady supply of one U partner-bound enzyme."),
        degradation(enzyme, 0.1 / T, source="Borrow TYW1 10 T lifetime."),
    )
))
start: dict[Stock, Quantity] = {thada: 1 * U, wdr6: 1 * U, cm: 0 * U, double: 0 * U}
