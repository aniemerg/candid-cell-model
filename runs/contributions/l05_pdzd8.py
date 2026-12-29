"""Redistribute the ORP-accessible PS cohort during late endosome contact.

R03 Q8NEN9 GO:0170016 IDA 553983 and PMID 31636202 support recruitment
at GTP-Rab7 contacts. PMID 36465123 (mouse brain, cell and lipid transfer
assays) motivates PS as cargo. Neither fixed PS/sterol stoichiometry nor
a human gradient is assumed. Only the exchangeable PS tracer is tracked.

Compare with contact activity zero at fixed initial ER and surface PI4P
inputs. As MCC activates Rab7, transfer lowers PS available for ORP6/8.
Each transfer preserves summed ER and endosomal tracer, excluding ORP flux.
"""

from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, reads_amount
from runs.contributions.l05_orp6 import er_ps
from runs.contributions.l08_mcc import gtp
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class ContactTransfer(Component):
    source = (
        "Rapid tether equilibration, half recruited at half the initial 1 U "
        "Rab7 cohort. Assume equal effective capacities and a maximal "
        "0.25/T transfer hazard at 1 U carrier, on MCC reset timescale."
    )
    carrier: Stock = reads_amount(U)
    rab: Stock = reads_amount(U)
    er: Stock = reads_amount(U)
    late: Stock = reads_amount(U)
    activity = parameter(0.25 / (U * T), nonnegative=True)
    _hazard = activity * carrier * rab / (0.5 * U + rab)
    deliver = flow(source=er, target=late, rate=_hazard * er, publish_total=True)
    recover = flow(source=late, target=er, rate=_hazard * late, publish_total=True)


active = cell.stock(cytosol, "er_pdzd8", U)
late_ps = cell.stock(cytosol, "late_endosome_ps", U)
transfer = ContactTransfer(carrier=active, rab=gtp, er=er_ps, late=late_ps)
supply = synthesis(active, 0.1 * U / T, source="Assume steady ER insertion at 1 U.")
loss = degradation(active, 0.1 / T, source="Borrow MCC mean lifetime of 10 T.")
parts: tuple[Component, ...] = (transfer, supply, loss)
start: dict[Stock, Quantity] = {active: 1 * U, late_ps: 0 * U}
