"""Cardiac ALPK2 competes with ACTC1 decoration for available TPM1.

Q86TB3 RHEA:17989. PMC11599786 Fig 3 supports human ALPK2-dependent
TPM1 Ser283 phosphorylation in a heterologous system. Consider a
cardiac cohort with one accessible TPM1 site per free dimer, no second
site or phosphatase in the window. Assume cytosolic accessibility.
No inferred effect on contraction or calcium sensitivity.

At 7 U mature ACTC1 and 1 U each troponin and dimer, compare 0 and
1 U ALPK2. Count modified incorporation by extent before both routes
merge at blocked units. One ATP becomes ADP per modified dimer, so
myosin shares the cost. Marked dimers plus their cumulative incorporation
equal gross phosphorylation. Each assembled unit removes seven actins.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs import protein_turnover as pt
from runs.contributions.l01_actc1 import mature, route, tropomyosin, troponin
from runs.contributions.l01_cardiac import blocked
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class CardiacTpm1(Component):
    source = (
        "PMC11599786. Assume dilute 1/T transfer at unit enzyme and ATP, "
        "buffered Mg and protons, equal assembly to unmodified ACTC1 route."
    )
    enzyme: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    dimer: Stock = reads_amount(U)
    modified: Stock = reads_amount(U)
    actin: Stock = reads_amount(U)
    tnn: Stock = reads_amount(U)
    unit: Stock = reads_amount(U)
    activity = parameter(1 / (U * U * T), nonnegative=True)
    mark = cycle(rate=activity * enzyme * atp * dimer,
                 per_cycle=[move(1, atp, adp), move(1, dimer, modified)], publish_extent=True)
    assemble = cycle(rate=route.assembly * actin * modified * tnn / 7,
                     per_cycle=[spend(7, actin), spend(1, modified), spend(1, tnn), form(1, unit)],
                     publish_extent=True)


active = cell.stock(cytosol, "cardiac_active_alpk2", U)
marked = cell.stock(cytosol, "cardiac_tpm1_dimer_ps283", U)
start: dict[Stock, Quantity] = {active: 0 * U, marked: 0 * U}
parts: tuple[Component, ...] = (
    CardiacTpm1(enzyme=active, atp=atp_c, adp=adp_c, dimer=tropomyosin,
                modified=marked, actin=mature, tnn=troponin, unit=blocked),
    RemodelerAccess(pool=tropomyosin).named("cardiac_tpm1_access"),
    RemodelerAccess(pool=troponin).named("cardiac_troponin_access"),
    RemodelerAccess(pool=mature).named("cardiac_actc1_access"),
    pt.synthesis(active, 0 * U / T, source="Conditional cardiac kinase pulse."),
    pt.degradation(active, 0.1 / T, source="Assume 10 T cytosolic active lifetime."),
)
