"""Q99733 PMID 9325046 supports human NAP2 histone assembly.
PMC86548 reports a ternary complex with p300 and core histones.
Select a displaced canonical H2A-H2B dimer as cargo and assume
p300 leaves before delivery into an ANP32E vacancy. No acetylation
step attributed to the ternary complex. Compare VPS72 refill and
free p300 for AUTS2. Both bound states hold one dimer and one
chaperone site, with p300 only in the ternary state.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l02_hirip3 import CanonicalRefill, displaced, gap, h2a, RemodelerAccess
from runs.contributions.l02_integrin_ii import MatrixContact
from runs.contributions.l07_auts2 import p300
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation, synthesis


class NapTwoDelivery(CanonicalRefill):
    source = "Assume HIRIP3 capture and refill 1/(U T), dimer dissociation 0.5/T."


class NapTwoCoactivator(MatrixContact):
    source = "Match dimer capture and release for reversible p300 association with loaded NAP2."


free, held, ternary = states = tuple(cell.stock(nucleus, name, U) for name in (
    "available_nap1l4", "nap1l4_h2a_h2b", "nap1l4_h2a_h2b_p300",
))
parts: tuple[Component, ...] = (
    NapTwoDelivery(free=free, cargo=displaced, held=held, vacant=gap, restored=h2a),
    NapTwoCoactivator(receptor=held, matrix=p300, bound=ternary),
    RemodelerAccess(pool=held).named("nap1l4_dimer_access"),
    RemodelerAccess(pool=free).named("nap1l4_free_access"),
    synthesis(free, 0 * U / T, source="Optional nuclear NAP2 arrival."),
    degradation(free, 0.1 / T, source="Assume free NAP1L1 lifetime."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
