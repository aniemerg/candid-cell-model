"""MAR00250 RHEA:30140. Choose cytosolic ACOT1 Q86TX2. Capture
of ELOVL6 pathway product leaves fewer sites for oleoyl hydrolysis.
Borrow 1 U midpoint and 1/T chemistry of l06_acot1 using 2/(U T)
capture and 1/T dissociation. Bound sites protected from free loss.
Return free C18:0 via P33121 ACSL1 with the dilute C18:1 ligation rate.
Each full loop returns CoA and the C18 chain, spending one ATP to
AMP and pyrophosphate. Include enzyme-bound ester in both balances.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.contributions.l06_acot1 import active
from runs.contributions.l06_scd5 import stearoyl, coa
from runs.contributions.l06_acsl1_oleate import LongAcidActivation, ligase, atp_c, amp, ppi
from runs.contributions.l09_turnover import Access


class StearoylHydrolysis(Component):
    source = __doc__
    held: Stock = reads_amount(U)
    acid: Stock = reads_amount(U)
    active: Stock = reads_amount(U)
    stearoyl: Stock = reads_amount(U)
    coa: Stock = reads_amount(U)
    capture = parameter(2 / (U * T), nonnegative=True)
    escape = parameter(1 / T, nonnegative=True)
    turnover = parameter(1 / T, nonnegative=True)
    bind = cycle(rate=capture * active * stearoyl,
                 per_cycle=[spend(1, active), spend(1, stearoyl), form(1, held)])
    off = cycle(rate=escape * held,
                per_cycle=[spend(1, held), form(1, active), form(1, stearoyl)])
    hydrolyse = cycle(rate=turnover * held,
                      per_cycle=[spend(1, held), form(1, active), form(1, acid), form(1, coa)],
                      publish_extent=True)


held = cell.stock(cytosol, "acot1_stearoyl_coa", U)
acid = cell.stock(cytosol, "stearate", U)
reaction = StearoylHydrolysis(
    held=held,
    acid=acid,
    active=active,
    stearoyl=stearoyl,
    coa=coa,
)
parts: tuple[Component, ...] = (reaction, 
    Access(pool=active).named("free_acot1_access"),
    Access(pool=held).named("acot1_c18_access"),
    Access(pool=stearoyl).named("cytosolic_stearoyl_access"),
    LongAcidActivation(enzyme=ligase, acid=acid, free=coa, acyl=stearoyl,
                       atp=atp_c, amp=amp, ppi=ppi).named("acsl1_stearate"),
)
start: dict[Stock, Quantity] = {
    held: 0 * U,
    acid: 0 * U,
}
