"""FOXL2 SUMO1 limits STAR replacement in a steroidogenic cohort.

R-HSA-3968414. doi:10.1371/journal.pone.0009477 Fig 5D, human
STAR promoter reporter, and protein stability assays motivate stronger
repression and slower loss of the tagged pool. Borrow direction only
for an ovarian granulosa context. Collapse multiple promoter motifs
into a rapid occupancy response. Apply to the existing effective STAR
supply, preserving translation and mitochondrial arrival in that term.
No effect on an already resident STAR pulse.

Compare matched positive STAR supply and FOXL2 pulses with different
PIAS1 availability. As STAR turns over, less replacement limits inner
membrane cholesterol delivery to CYP11A1. One representative tag per
modified factor, leaving with fragments on loss unless edited first.
"""
from cellmodel import Component, Flow, Quantity, Stock, T, U, control, parameter, reads_amount, reads_flow
from runs.contributions import l03_star as transport
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.contributions.l08_hnrnpc import PoreSumoylation, protease
from runs.contributions.l09_arf import charged, free, released
from runs.contributions.l10_pias1 import pias1
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import Synthesis, degradation, synthesis


class Foxl2Sumo(PoreSumoylation):
    source = "Assume PIAS1 1/T transfer at unit donor and ligase, rapid access to pooled SUMO editing."


class StarRepression(Component):
    source = "Assume 1 U half repression for plain FOXL2 and twice the weight for SUMO1-FOXL2."
    plain: Stock = reads_amount(U)
    tagged: Stock = reads_amount(U)
    delivery: Flow = reads_flow(U / T)
    gain = parameter(2, nonnegative=True)
    repress = control(target=delivery, replace=delivery.baseline * (1 * U / (1 * U + plain + gain * tagged)))


supply, = (p for p in transport.parts if isinstance(p, Synthesis) and p.protein.key == transport.star.key)
plain = cell.stock(nucleus, "free_foxl2", U)
tagged = cell.stock(nucleus, "sumo1_foxl2", U)
parts: tuple[Component, ...] = (
    Foxl2Sumo(ligase=pias1, protease=protease, client=plain, tagged=tagged,
              donor=charged, e2=free, sumo=released),
    StarRepression(plain=plain, tagged=tagged, delivery=supply.produce),
    RemodelerAccess(pool=plain).named("foxl2_access"),
    RemodelerAccess(pool=tagged).named("sumo_foxl2_access"),
    synthesis(plain, 0 * U / T, source="Conditional FOXL2 pulse."),
    degradation(plain, 0.1 / T, source="Borrow FOXA2 10 T lifetime."),
    degradation(tagged, 0.05 / T, source="Illustrative twofold stabilization."),
)
start: dict[Stock, Quantity] = {plain: 0 * U, tagged: 0 * U}
