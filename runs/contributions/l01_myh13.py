"""Resolve ADP residence on active extraocular myosin heads.

Q9UKX3. PMID 23908353 recombinant human actomyosin ADP dissociation
constants were 352 ± 9 µM for extraocular and 80 ± 15 µM for IIa.
Use only their ratio. Normalize IIa to 1 U and assume equal on-rates,
so the extraocular head releases ADP 4.4 times faster. Do not infer
velocity from equilibrium measurements.

Supply preassembled head equivalents instead of the generic fast
cohort. At equal head and calcium pulses vary release and compare
local CKM recharge. Count bound ADP in local adenylates. One head
moves into the ADP state per ATP hydrolysis, releasing phosphate.
Rebinding alone releases no phosphate. Assume permissive actin
and constant light chains over a brief cycle window.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l01_mylk2 import calcium
from runs.contributions.l01_myom1 import local_atp, local_adp
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_nak import phosphate_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class ExtraocularCycle(Component):
    source = (
        "Borrow fast skeletal head 1/(U T) turnover and 1 U calcium "
        "midpoint. Assume 1/(U T) ADP rebinding, rapid actin access, "
        "buffered water and negligible depletion of free calcium."
    )
    head: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    ca: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    activity = parameter(1 / (U * T), nonnegative=True)
    bind = parameter(1 / (U * T), nonnegative=True)
    off = parameter((352 / 80) / T, nonnegative=True)
    work = cycle(rate=activity * head * atp * ca / (1 * U + ca),
                 per_cycle=[move(1, head, bound), spend(1, atp), form(1, pi)], publish_extent=True)
    reload = cycle(rate=bind * head * adp, per_cycle=[move(1, head, bound), spend(1, adp)])
    release = cycle(rate=off * bound, per_cycle=[move(1, bound, head), form(1, adp)])


head = cell.stock(cytosol, "available_myh13_heads", U)
bound = cell.stock(cytosol, "myh13_head_adp", U)
parts: tuple[Component, ...] = (
    Access(pool=head).named("myh13_access"),
    synthesis(head, 0 * U / T, source="Optional mature extraocular head supply."),
    degradation(head, 0.01 / T, source="Borrow unengaged fast head lifetime 100 T."),
    ExtraocularCycle(head=head, bound=bound, ca=calcium, atp=local_atp, adp=local_adp, pi=phosphate_c),
)
start: dict[Stock, Quantity] = {head: 0 * U, bound: 0 * U}
