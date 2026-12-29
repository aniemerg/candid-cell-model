"""Q9H3Y6 R-HSA-8849102, PMID 25897081. In vitro SRMS phosphorylation
of PTK6 Tyr447 supports an inhibitory route. Treat supplied active
adhesion PTK6 as Tyr342-phosphorylated and accessible to cytosolic
SRMS. Each conversion adds one phosphate to that cohort. No stable
kinase complex or reactivation over the pulse. Include both forms
and active loss when tracking PTK6, and compare CRK capture.
"""

from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend,
)
from cellmodel import move
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l10_ptk6 import active as ptk6
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class Ptk6Inhibition(Component):
    source = (
        "Assume one ATP per Tyr447 modification with the same dilute "
        "transfer scale as PTK6 acting on paxillin, 1/T at unit kinase "
        "and ATP. Treat the inhibitory state as fully inactive."
    )
    kinase: Stock = reads_amount(U)
    target: Stock = reads_amount(U)
    inhibited: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    activity = parameter(1 / (U * U * T), nonnegative=True)
    mark = cycle(rate=activity * kinase * target * atp,
                 per_cycle=[move(1, target, inhibited), move(1, atp, adp)], publish_extent=True)


active = cell.stock(cytosol, "active_srms", U)
inhibited = cell.stock(cytosol, "ptk6_py342_py447", U)
reaction = Ptk6Inhibition(kinase=active, target=ptk6, inhibited=inhibited, atp=atp_c, adp=adp_c)
parts: tuple[Component, ...] = (
    reaction,
    Access(pool=ptk6).named("active_ptk6_access"),
    synthesis(active, 0.1 * U / T, source="Assume balanced maturation at 1 U active enzyme."),
    degradation(active, 0.1 / T, source="Illustrative mean active lifetime 10 T."),
)
start: dict[Stock, Quantity] = {active: 1 * U, inhibited: 0 * U}
