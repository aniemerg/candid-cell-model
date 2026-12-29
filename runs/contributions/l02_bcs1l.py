"""Q9Y276, R-HSA-9866291. Matrix-facing BCS1L acts on folded UQCRFS1.

Supply an additional l03_uqcc6 completion set only after positioning
one cluster-loaded Rieske protein across the inner membrane. Each
reserved set includes the other late partners for one catalytic unit.
Readiness represents availability for completion, not free release
into the intermembrane space. Preexisting ready sets bypass this step.
PMC11143374 mammalian Bcs1L structures motivate a concerted ring cycle.
Use one ATP per subunit of a heptamer as a replaceable budget, not a
measured coupling ratio.

GP-Q9Y276-0034551. Non-dividing primary human hepatocyte BCS1L
half-lives are 192.055 and 197.367 h (Mathieson et al., PMID 29449567,
row 507, gene-level). The mean is applied below on the 10 min per T
clock the other matrix modules use, replacing an assumed 20 T lifetime
for the free ring. It pools free and client-bound rings, so it is a
proxy for the free pool; rings holding UQCRFS1 stay protected, as
before.
"""
from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, form, move, parameter,
    proportional, reads_amount, share, spend,
)
from runs.contributions.l03_uqcc6 import partners
from runs.contributions.l10_exchange import atp_m, adp_m
from runs.contributions.l10_respiration import phosphate
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class RieskePositioning(Component):
    source = (
        "Assume 1 T loading at unit free rings. Approximate ATP "
        "dependence by a single half scale of 1 U, matching COMB "
        "completion at unit ATP and late sets. Water and H+ implicit."
    )
    ring: Stock = reads_amount(U)
    rieske: Stock = reads_amount(U)
    loaded: Stock = reads_amount(U)
    remaining: Stock = reads_amount(U)
    ready: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    limit = parameter(2 / T, nonnegative=True)
    access = share(ring, capacity=limit * ring, grant=proportional)
    capture = parameter(1 / (U * T), nonnegative=True)
    transfer = parameter(1 / (U * T), nonnegative=True)
    bind = cycle(rate=capture * ring * rieske,
                 per_cycle=[move(1, ring, loaded), spend(1, rieske)])
    translocate = cycle(
        rate=transfer * loaded * remaining * atp / (atp + 1 * U),
        per_cycle=[move(1, loaded, ring), move(1, remaining, ready),
                   move(7, atp, adp), form(7, pi)],
        publish_extent=True,
    )


active, rieske, loaded, remaining = (
    cell.stock(matrix, name, U) for name in (
        "active_bcs1l_ring", "folded_holo_uqcrfs1", "bcs1l_uqcrfs1", "ciii_sets_without_rieske",
    )
)
retirement = 0.693147 / (194.711 * 6 * T)
parts: tuple[Component, ...] = (
    RieskePositioning(ring=active, rieske=rieske, loaded=loaded, remaining=remaining,
                      ready=partners, atp=atp_m, adp=adp_m, pi=phosphate),
    synthesis(active, retirement * (1 * U), source="Assume balance at unit free ring."),
    degradation(active, retirement, source="Measured hepatocyte half-life, PMID 29449567 row 507."),
)
start: dict[Stock, Quantity] = {
    active: 1 * U, rieske: 0 * U, loaded: 0 * U, remaining: 0 * U,
}
