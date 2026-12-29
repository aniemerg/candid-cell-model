"""PMID 18614045 describes mammalian PP4C:R2:R3beta and
replication-associated gamma-H2AX turnover with direct activity in
mononucleosomes. Supply only the optional Ser139-phosphorylated,
Tyr142-unmodified cohort. Assume the latter site enters the existing
BAZ1B pool after release. This partition of access is illustrative.
No checkpoint response or additional writer inferred.

At equal R2, compare R3B pulses for available R1-assigned PP4,
HDAC3 activity and H2AX returned to Tyr142 turnover. Include active
trimer in the PPP4C, R2 and R3B totals. Existing PP4C replacement
via R1 only. One Pi per dephosphorylation with buffered water and
rapid phosphate exchange as for EYA3. Count the new cohort once
alongside all three l10_eya3 histone states.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions import l07_pp4 as pp, l10_eya3 as histone
from runs.contributions.l07_ctbp import CtBPContact
from runs.contributions.l09_turnover import Access
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import synthesis, degradation


class H2axReturn(Component):
    source = "Borrow the HDAC3 PP4 unit-input scale, 1/(U T), without inferring equal affinity."
    enzyme: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    vacant: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    activity = parameter(1 / (U * T), nonnegative=True)
    clear = cycle(rate=activity * enzyme * marked,
                  per_cycle=[move(1, marked, vacant), form(1, pi)], publish_extent=True)


free, active, marked = states = tuple(cell.stock(nucleus, k, U) for k in (
    "free_ppp4r3b", "ppp4c_r2_r3b", "h2ax_s139p_y142_free",
))
parts: tuple[Component, ...] = (
    synthesis(free, 0 * U / T, source="Optional free regulatory subunit supply."),
    degradation(free, 0.05 / T, source="Assume 20 T free lifetime as for assigned PP4C."),
    Access(pool=free).named("ppp4r3b_access"),
    Access(pool=pp.r2_pool).named("ppp4c_r2_access"),
    # Match PP4 partition, 1/(U T) association and 0.5/T release.
    CtBPContact(reader=free, free=pp.r2_pool, bound=active).named("pp4r3b_recruitment"),
    H2axReturn(enzyme=active, marked=marked, vacant=histone.vacant, pi=histone.phosphate_c),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
