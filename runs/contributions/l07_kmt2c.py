"""An enhancer-associated KMT2C assembly competes for WRAD.

R-HSA-5159245 and PMID 24081332 support enhancer monomethylation.
Choose the KMT2C branch, with enhancer-specific partners implicit.
Track an intact WDR5-containing set without asserting that WDR5 is
required for catalysis. Shared open K4 tails proxy accessible enhancer
substrate. No inference of a particular enhancer or target transcript.

Compare 0 and 0.5 U free KMT2C at fixed KMT2B. One assembled KMT2C
withholds one WRAD from KMT2A and from exchange to KMT2B. K4me1
can accumulate even as delivery to K4me2 readers falls. Each transfer
costs one SAM and releases SAH. Count freed KMT2A against the sum of
all alternative assemblies. Original WRAD supply remains unchanged.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs import accessibility as ac, protein_turnover as pt
from runs.contributions.l07_kmt2a import K4Transfer, kmt2a, me0, me1, sam, sah
from runs.contributions.l07_kmt2b import WradExchange, free_a
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.nuclear_inventory import cell, nucleus


class EnhancerMono(K4Transfer):
    source = "PMID 24081332. Borrow KMT2A 0.3/(U² T) open-fraction rate with buffered protons."


free_c = cell.stock(nucleus, "wrad_free_kmt2c", U)
active = cell.stock(nucleus, "assembled_kmt2c_wrad", U)
start: dict[Stock, Quantity] = {free_c: 0 * U, active: 0 * U}
parts: tuple[Component, ...] = (
    WradExchange(original=kmt2a, released=free_a, catalyst=free_c,
                 assembled=active).named("wrad_kmt2c_exchange"),
    EnhancerMono(enzyme=active, substrate=me0, product=me1, donor=sam, spent=sah,
                 opened=ac.opened, closed=ac.closed),
    RemodelerAccess(pool=free_a).named("wrad_free_kmt2a_access"),
    RemodelerAccess(pool=free_c).named("wrad_free_kmt2c_access"),
    # WRAD return here and PPARG-site recruitment in l04_acsl1_pparg both draw on the assembly.
    RemodelerAccess(pool=active).named("assembled_kmt2c_wrad_access"),
    pt.synthesis(free_c, 0 * U / T, source="Optional enhancer-competent KMT2C input."),
    pt.degradation(free_c, 0.05 / T, source="Borrow free KMT2B 20 T lifetime and bound protection."),
)
