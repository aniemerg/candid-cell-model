"""P50502. Does HIP residence reduce the availability of K18 for K8?

PMID 8721986 and doi:10.1038/nsmb.2608 support HIP oligomer binding
to Hsc70 and structural exclusion of exchange factors in a rat HIP
study. Apply to the DNAJB6b pulse via human HSPA8:ADP occupancy.
Select a HIP dimer with two independent opportunities, without direct
keratin recognition or assuming that two clients must co-assemble.
Require HIP release before ADP exchange on each HSPA8.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l02_dnajb6 import engaged
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class HIPResidence(Component):
    source = (
        "Assume 1/(U T) encounter per vacant site and 2 T residence "
        "per engaged site. Count binding and release multiplicities "
        "explicitly. No ATP hydrolysis assigned to HIP."
    )
    dimer: Stock = reads_amount(U)
    cargo: Stock = reads_amount(U)
    single: Stock = reads_amount(U)
    double: Stock = reads_amount(U)
    encounter = parameter(1 / (U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    bind = cycle(rate=2 * encounter * dimer * cargo,
                 per_cycle=[move(1, dimer, single), spend(1, cargo)])
    release = cycle(rate=off * single, per_cycle=[move(1, single, dimer), form(1, cargo)])
    fill = cycle(rate=encounter * single * cargo,
                 per_cycle=[move(1, single, double), spend(1, cargo)], publish_extent=True)
    vacate = cycle(rate=2 * off * double, per_cycle=[move(1, double, single), form(1, cargo)])


dimer, single, double = states = tuple(cell.stock(cytosol, "st13_dimer_" + name, U) for name in (
    "free", "one_hspa8_adp_k18", "two_hspa8_adp_k18",
))
# PMID 29449567 primary hepatocyte 85.259 and 110.381 h. Assume
# mean at 10 min/T for free dimers only. Total 359000 copies per
# cell (PMID 35579278) cannot specify the available dimer amount.
loss = 0.693147 / (97.82 * 6 * T)
parts: tuple[Component, ...] = (
    HIPResidence(dimer=dimer, cargo=engaged, single=single, double=double),
    Access(pool=dimer).named("hip_dimer_access"),
    Access(pool=single).named("hip_single_access"),
    Access(pool=engaged).named("hip_hspa8_k18_access"),
    synthesis(dimer, 0 * U / T, source="Optional assembled HIP input."),
    degradation(dimer, loss, source="Mean hepatic lifetime proxy for available HIP."),
)
# At fixed DNAJB6b compare K8/K18 pairing and cytosolic HSPA8
# across HIP pulses. Add single + 2 double to each of K18, HSPA8
# and ADP totals, single + double to occupied HIP dimers.
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
