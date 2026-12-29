"""CPX-1969 and PMC5880139. Reconstituted MED12 engages
cyclin C-CDK8. Supply one MED13 per completed module, assuming
incorporation after MED12. No independent kinase substrate assigned.
Resolve assembly of a supplemental cohort from initially unassigned
nuclear cyclin C, without counting the resident modules again.
Replace equal preassembled CDK8 input when comparing MED12 supply.

Follow Mediator available to Pol II docking and cyclin C left
for CDK3. Count each completed module in both CDK8 and cyclin C
totals whether free or bound to core. Assume stable module once
complete. Other than free CDK8 and cyclin C use closed pulses.
Borrow cyclin C-CDK3 unit partner capture in 1 T and 2 T residence.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l04_cdk2 import CyclinBinding
from runs.contributions.l05_cdk3 import cyclin
from runs.contributions.l05_cap import CapPartner
from runs.contributions.l07_mediator import ckm
from runs.contributions.l09_turnover import Access
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation, synthesis


class Med13Completion(Component):
    source = "Assume stable assembly in 1 T at unit partner concentrations."
    intermediate: Stock = reads_amount(U)
    partner: Stock = reads_amount(U)
    complete: Stock = reads_amount(U)
    loading = parameter(1 / (U * T), nonnegative=True)
    join = cycle(rate=loading * intermediate * partner,
                 per_cycle=[spend(1, intermediate), spend(1, partner), form(1, complete)])


kinase, pair, med12, med13, trimer = states = tuple(
    cell.stock(nucleus, name, U) for name in (
        "free_cdk8", "cyclin_c_cdk8", "available_med12", "available_med13", "med12_cyclin_c_cdk8",
    )
)
parts: tuple[Component, ...] = (
    synthesis(kinase, 0 * U / T, source="Optional CDK8 supply outside resident modules."),
    degradation(kinase, 0.1 / T, source="Borrow free CDK3 lifetime of 10 T."),
    Access(pool=kinase).named("free_cdk8_access"),
    Access(pool=pair).named("cyclin_c_cdk8_access"),
    Access(pool=trimer).named("med12_trimer_access"),
    CyclinBinding(kinase=kinase, cyclin=cyclin, active=pair).named("cdk8_cyclin_c"),
    CapPartner(cap=pair, partner=med12, occupied=trimer, association=1 / (U * T)).named("med12_binding"),
    Med13Completion(intermediate=trimer, partner=med13, complete=ckm),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
