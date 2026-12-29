"""Cytosolic CAMKK2 activates the existing CaMKIα-CaM pool.

Q96RR4, Q14012, PMIDs 7641687 and 15262966, CaM kinase cascade
review PMC NIHMS448938. Select direct activation-loop phosphorylation
(T177) by available CAMKK2 with rapid calcium/calmodulin exposure.
Do not require a stable complex. CaMKI remains CaM dependent after
priming. Resolve reversible disengagement without spending phosphate
again. Assume abundant CaM in this short pulse and buffer exchange
of calcium. No autonomous activity or CAMK1G substitution.

With preactivated CAMK1 absent and positive unmodified kinase,
compare a low versus unit calcium pulse. Follow ATP partition with
AMPK, EIF4G3 cap recruitment and SYN1 S9 marking. Each activation
consumes one ATP, retains CAMKK2 and produces ADP. Count one T177
phosphate in active and resting until protein loss. No phosphatase
assigned. Retain the existing active lifetime and zero basal source.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, move, parameter, reads_amount
from runs.contributions.l03_adipor1 import camkk2, calcium
from runs.contributions.l06_camk1 import active
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class AlphaActivation(Component):
    source = "Borrow CAMK1G 1 U Ca midpoint and 1/(U² T) transfer. Assume 1 T CaM switching."
    upstream: Stock = reads_amount(U)
    signal: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    competent: Stock = reads_amount(U)
    primed: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    k = parameter(1 / (U * U * T), nonnegative=True)
    switch = parameter(1 / T, nonnegative=True)
    _on = signal / (1 * U + signal)
    activate = cycle(rate=k * upstream * substrate * atp * _on,
                     per_cycle=[move(1, substrate, competent), move(1, atp, adp)], publish_extent=True)
    disengage = flow(source=competent, target=primed, rate=switch * competent * (1 - _on))
    engage = flow(source=primed, target=competent, rate=switch * primed * _on)


plain = cell.stock(cytosol, "unprimed_camk1_alpha", U)
resting = cell.stock(cytosol, "camk1_pt177_without_cam", U)
parts: tuple[Component, ...] = (
    AlphaActivation(upstream=camkk2, signal=calcium, substrate=plain, competent=active,
                    primed=resting, atp=atp_c, adp=adp_c),
    synthesis(plain, 0 * U / T, source="Optional neuronal CAMK1α cohort."),
    *(degradation(s, 0.1 / T, source="Match active CAMK1 10 T lifetime.") for s in (plain, resting)),
    *(RemodelerAccess(pool=s).named("camk1_alpha_" + name) for s, name in
      ((plain, "unprimed_access"), (active, "cam_access"), (resting, "resting_access"))),
)
start: dict[Stock, Quantity] = {plain: 0 * U, resting: 0 * U}
