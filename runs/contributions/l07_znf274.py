"""Recruit a portion of existing SETDB1 to ZNF gene ends.

Q96GC6, PMID 21170338. Human ZNF274 binds KAP1 directly. Depletion
lowered local KAP1, SETDB1 and K9me3 at selected ZNF genes. Represent
ZNF274 on chromatin as the incoming pool and KAP1 modification as
permissive. Assume the ATF7IP-associated writer can be recruited intact.
Use the same transfer coefficient as away from these sites. Localization
alone implies neither catalytic activation nor transcriptional repression.

At fixed TRIM28, ZNF350 and ATF7IP pulses compare with and without
site-bound ZNF274. Count both docked states in KAP1 and the last in
SETDB1. Local write extent contributes to the existing HP1 substrate,
one shared K9me2 and SAM per event. Approximate adjacent K9 composition
by bulk fractions. Competition can lower ZNF350-associated CHD3 capture
even if aggregate K9 methyl transfer changes little.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs import protein_turnover as pt
from runs.contributions.l07_atf7ip import Setdb1Trimethylation, active, me2, me3, sam, sah
from runs.contributions.l07_hmgn3 import NucleosomeContact
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.contributions.l07_trim28 import trim28
from runs.nuclear_inventory import cell, nucleus


class Znf274Contact(NucleosomeContact):
    source = "PMID 21170338. Assume sequential 1:1 docking at 1/(U T) with 2 T residence."


znf, pair, local = (
    cell.stock(nucleus, key, U) for key in
    ("znf274_on_znf_ends", "znf274_kap1", "znf274_kap1_atf7ip_setdb1")
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (znf, pair, local)}
parts: tuple[Component, ...] = (
    pt.synthesis(znf, 0 * U / T, source="Optional chromatin-associated ZNF274 pulse."),
    pt.degradation(znf, 0.1 / T, source="Borrow free KAP1 10 T lifetime, protect assemblies."),
    Znf274Contact(reader=znf, free=trim28, bound=pair).named("znf274_kap1_capture"),
    Znf274Contact(reader=pair, free=active, bound=local).named("znf274_writer_capture"),
    Setdb1Trimethylation(enzyme=local, substrate=me2, product=me3, sam=sam, sah=sah).named("znf274_local_write"),
    *(RemodelerAccess(pool=s).named(f"znf274_access_{i}") for i, s in enumerate((znf, pair, active))),
)
