"""Calcium-dependent limited proteolysis of accessible free talin1.

R03 CPX-2674 (ECO:0000353), one CAPN2 with one CAPNS1. PMC3319578
reports head/rod and C-terminal talin cleavage sites for calpain2.
Resolve the head/rod cut only. Neither fragment replaces intact talin
in the existing actin-linked beta1 engagement. Other roles unresolved.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, parameter, reads_amount, spend
from runs.contributions.l01_cardiac import calcium
from runs.contributions.l09_turnover import Access
from runs.contributions.l12_krit1 import talin
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class CalciumGate(Component):
    source = (
        "CPX-2674 Complex properties describes two calcium-binding core "
        "domains. Use a squared response as a cooperative proxy, neglecting "
        "calcium buffering by this protease cohort. At 1 U free calcium "
        "assume equal activation and relaxation hazards of 1/T."
    )
    available: Stock = reads_amount(U)
    inactive: Stock = reads_amount(U)
    active: Stock = reads_amount(U)
    activation = parameter(1 / (U * U * T), nonnegative=True)
    relaxation = parameter(1 / T, nonnegative=True)
    activate = flow(source=inactive, target=active, rate=activation * available * available * inactive)
    relax = flow(source=active, target=inactive, rate=relaxation * active)


class TalinCleavage(Component):
    source = (
        "PMC3319578. Assume prebound beta1 contacts protected during the "
        "pulse. At 0.25 U active protease assume half the 0.5/T attachment "
        "release hazard in l12_krit1. Calpastatin folded into activity."
    )
    enzyme: Stock = reads_amount(U)
    intact: Stock = reads_amount(U)
    head: Stock = reads_amount(U)
    rod: Stock = reads_amount(U)
    activity = parameter(1 / (U * T), nonnegative=True)
    cut = cycle(
        rate=activity * enzyme * intact,
        per_cycle=[spend(1, intact), form(1, head), form(1, rod)],
        publish_extent=True,
    )


inactive = cell.stock(cytosol, "resting_m_calpain", U)
active = cell.stock(cytosol, "active_m_calpain", U)
head = cell.stock(cytosol, "talin1_head", U)
rod = cell.stock(cytosol, "talin1_rod", U)
gate = CalciumGate(available=calcium, inactive=inactive, active=active)
cleavage = TalinCleavage(enzyme=active, intact=talin, head=head, rod=rod)
supply = synthesis(inactive, 0.025 * U / T, source="Assume balanced assembly at 0.25 U resting.")
loss = degradation(inactive, 0.1 / T, source="Assume 10 T idle lifetime, active form protected.")
parts: tuple[Component, ...] = (
    gate, cleavage, supply, loss,
    Access(pool=inactive).named("calpain_access"), Access(pool=talin).named("talin_access"),
    # l01_cast_capn2 binds the activated form, which also relaxes.
    Access(pool=active).named("active_m_calpain_access"),
)
start: dict[Stock, Quantity] = {inactive: 0.25 * U, active: 0 * U, head: 0 * U, rod: 0 * U}
