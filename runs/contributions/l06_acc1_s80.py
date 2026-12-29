"""OPM-P54646-Q13085. Compare ELOVL6 and FASN malonyl use at
equal HLCS flux with varying alpha2 AMPK activity. Only unloaded
holo ACC1 competes for marking, KIF12 capture and carbon fixation.
Carboxybiotin can finish transfer. One biotin remains bound to
each inhibited site until retirement. No bicarbonate spent on marking.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l05_acaca import active, atp_c, adp_c
from runs.contributions.l10_alpha2 import active as kinase
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation


class AccOneInhibition(Component):
    source = (
        "PMID 29772612 recombinant human ACC1, stronger phosphorylation "
        "inhibition below 2 mM citrate. Model the strongly inhibited "
        "limit with Ser80 alone, no other sites resolved. Assume the "
        "active alpha2-beta1-gamma3 complex accepts ACC1 at the basal "
        "ACC2 coefficient 0.4/(U² T) from l03_prkaa2_acc2. Ignore "
        "phosphatase return over this short pulse."
    )
    kinase: Stock = reads_amount(U)
    holo: Stock = reads_amount(U)
    inhibited: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    activity = parameter(0.4 / (U * U * T), nonnegative=True)
    mark = cycle(rate=activity * kinase * holo * atp,
                 per_cycle=[move(1, holo, inhibited), move(1, atp, adp)], publish_extent=True)


inhibited = cell.stock(cytosol, "holo_acc1_ps80", U)
parts: tuple[Component, ...] = (
    AccOneInhibition(kinase=kinase, holo=active, inhibited=inhibited, atp=atp_c, adp=adp_c),
    degradation(inhibited, 0.05 / T, source="Borrow free holo ACC1 lifetime including biotin loss."),
)
start: dict[Stock, Quantity] = {inhibited: 0 * U}
