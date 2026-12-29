"""PKA gating of the DUSP9 contribution to MAPK turnover.

Q99956, PMID 21908610. PKA phosphorylation of Ser58 blocks ERK2 and
p38alpha binding in vitro. Count modified molecules as docking-deficient
while preserving the enzyme. Use the p38 cohort only for an alpha-dominant
pulse. Supply DUSP9 in a compatible coexpression context. Retain marked
phosphatase and its phosphate over the observation interval.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l03_pkig import active as pka
from runs.contributions.l04_ksrp import active as p38
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_dusp7 import active as erk, erk2
from runs.contributions.l10_exchange import adp_c, atp_c
from runs.contributions.l10_nak import phosphate_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class KinaseDockingLoss(Component):
    source = (
        "Borrow TENT2 PKA coefficient and DUSP7 two-phosphate reset "
        "with no intermediate accumulation. Assume 1 U shared binding "
        "scales and equal 1/T limiting rates. Buffer water and protons."
    )
    available: Stock = reads_amount(U)
    blocked: Stock = reads_amount(U)
    kinase: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    erk: Stock = reads_amount(U)
    p38: Stock = reads_amount(U)
    erk_plain: Stock = reads_amount(U)
    p38_plain: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    activity = parameter(0.25 / (U * U * T), nonnegative=True)
    turnover = parameter(1 / T, nonnegative=True)
    _scale = turnover * available / (1 * U + erk + p38)
    switch = cycle(rate=activity * kinase * atp * available,
                   per_cycle=[move(1, atp, adp), move(1, available, blocked)], publish_extent=True)
    reset_erk = cycle(rate=_scale * erk,
                      per_cycle=[move(1, erk, erk_plain), form(2, pi)], publish_extent=True)
    reset_p38 = cycle(rate=_scale * p38,
                      per_cycle=[move(1, p38, p38_plain), form(2, pi)], publish_extent=True)


active = cell.stock(cytosol, "available_dusp9", U)
blocked = cell.stock(cytosol, "dusp9_ps58", U)
plain = cell.stock(cytosol, "unphosphorylated_p38", U)
parts: tuple[Component, ...] = (
    KinaseDockingLoss(available=active, blocked=blocked, kinase=pka, atp=atp_c, adp=adp_c,
                      erk=erk, p38=p38, erk_plain=erk2, p38_plain=plain, pi=phosphate_c),
    Access(pool=active).named("available_dusp9_access"),
    synthesis(active, 0 * U / T, source="Optional DUSP9 pulse."),
    degradation(active, 0.1 / T, source="Borrow DUSP6 illustrative 10 T lifetime."),
)
start: dict[Stock, Quantity] = {active: 0 * U, blocked: 0 * U, plain: 0 * U}
