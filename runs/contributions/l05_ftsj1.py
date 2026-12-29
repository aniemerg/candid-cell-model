"""Resolve loop methylation between TRMT5 and TYW1 in a tRNA-Phe cohort.

R-HSA-9024159. Human FTSJ1–THADA structure doi:10.1038/s42003-025-08278-3
supports C32 recognition. PMID 32558197 supports FTSJ1–WDR6 methylation
at G34 after m1G37 and enhancement of later wybutosine maturation.
Choose C32 first for this cohort without claiming universal ordering.
Resolve WDR6 recruitment (Q9NNW5, PMID 32558197, in vitro activity)
and THADA recruitment from a finite free FTSJ1 pool. Assume exclusive
1:1 binding for this cohort and equal affinities as a null estimate.
Only free subunits turn over. Count FTSJ1 across both complexes and
free enzyme, and WDR6 across free partner and G34 enzyme.

For explicit ordering set l05_tyw1.reaction.activity to zero to omit
the generic bypass. Supply the TRMT5 precursor and compare C32 activity
on/off at matched WDR6, pyruvate and SAM. Count one SAH per loop mark
and measure TYW1 extent separately from these transfers. Both TYW1
routes use the same enzyme and end in the existing TYW2 substrate.
"""

from cellmodel import cycle, form, spend, Component, Quantity, Stock, T, U, parameter, proportional, reads_amount, share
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


class PartnerBinding(Component):
    source = "Assume exchange at 0.5/T at 1 U free partner, balanced at unit pools."
    core: Stock = reads_amount(U)
    partner: Stock = reads_amount(U)
    assembled: Stock = reads_amount(U)
    binding = parameter(0.5 / (U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    recruit = cycle(
        rate=binding * core * partner,
        per_cycle=[spend(1, core), spend(1, partner), form(1, assembled)], publish_extent=True,
    )
    separate = cycle(
        rate=release * assembled,
        per_cycle=[spend(1, assembled), form(1, core), form(1, partner)], publish_extent=True,
    )


core = cell.stock(cytosol, "free_ftsj1", U)
free_wdr6 = cell.stock(cytosol, "free_wdr6", U)
free_thada = cell.stock(cytosol, "free_thada", U)
thada = cell.stock(cytosol, "active_ftsj1_thada", U)
wdr6 = cell.stock(cytosol, "active_ftsj1_wdr6", U)
cm = cell.stock(cytosol, "trna_phe_cm32_m1g37", U)
double = cell.stock(cytosol, "trna_phe_cm32_gm34_m1g37", U)
allocation = LoopAccess(precursor=ring.substrate)
first = LoopMethylation(enzyme=thada, substrate=ring.substrate, product=cm, donor=sam, spent=sah).named("ftsj1_c32")
second = LoopMethylation(enzyme=wdr6, substrate=cm, product=double, donor=sam, spent=sah).named("ftsj1_g34")
close = ring.WyosineRing(active=ring.active, substrate=double, met=ring.met, deoxy=ring.deoxy,
                         sam=sam, pyruvate=ring.pyruvate, gas=ring.gas, early=ring.early).named("tyw1_after_ftsj1")
parts: tuple[Component, ...] = (
    allocation, first, second, close,
    PartnerBinding(core=core, partner=free_wdr6, assembled=wdr6).named("assemble_g34"),
    PartnerBinding(core=core, partner=free_thada, assembled=thada).named("assemble_c32"),
    *(LoopAccess(precursor=subunit).named("ftsj1_loopaccess").named("l05_ftsj1_loopaccess").named("l05_ftsj1_loopaccess") for subunit in (core, free_wdr6, free_thada)),
    *(
    part for enzyme in (core, free_thada, free_wdr6) for part in (
        synthesis(enzyme, 0.1 * U / T, source="Assume steady supply of one U free subunit."),
        degradation(enzyme, 0.1 / T, source="Borrow TYW1 10 T lifetime."),
    )
))
start: dict[Stock, Quantity] = {
    core: 1 * U, free_wdr6: 1 * U, free_thada: 1 * U,
    thada: 1 * U, wdr6: 1 * U, cm: 0 * U, double: 0 * U}
