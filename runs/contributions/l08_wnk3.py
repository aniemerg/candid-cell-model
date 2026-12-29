"""Q9BYP7. PMC3242505 links WNK isoforms to SPAK/OSR1 activation
and NKCC1 phosphorylation. PMC1479760 identifies three NKCC1 target
threonines. Isolate a WNK3-SPAK branch. Assume free KLHL2 client
is kinase-competent and tagging ends access. Supply and removal of
that cohort include the existing pulse and KLHL2 processing.

Compare NKCC1 salt uptake at equal inactive surface substrate and
SPAK with varied KLHL2 recruitment. One effective activation phosphate
per SPAK and three per fully marked NKCC1 protomer. Include retired
active protein when counting bound phosphates. An activated protomer
joins the existing NKCC1 transport pool without duplicating its flux.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l08_nkcc1 import active
from runs.contributions.l09_klhl2 import client
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_exchange import adp_c, atp_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class WnkSpak(Component):
    source = (
        "Short phosphorylation pulse with Mg and protons buffered. "
        "Assume 1/T activation at unit enzyme and ATP, borrowing the "
        "ALK2 scale. Pool three sequential transfers at one third that "
        "rate and linear ATP dependence. Omit phosphatase recovery. "
        "Allow two pool equivalents/T for activation plus retirement."
    )
    wnk: Stock = reads_amount(U)
    idle: Stock = reads_amount(U)
    kinase: Stock = reads_amount(U)
    transporter: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    first = parameter(1 / (U * U * T), nonnegative=True)
    second = parameter((1 / 3) / (U * U * T), nonnegative=True)
    prime = cycle(rate=first * wnk * idle * donor,
                  per_cycle=[move(1, idle, kinase), move(1, donor, spent)], publish_extent=True)
    activate = cycle(rate=second * kinase * transporter * donor,
                     per_cycle=[move(1, transporter, marked), move(3, donor, spent)], publish_extent=True)


idle = cell.stock(cytosol, "available_spak", U)
kinase = cell.stock(cytosol, "active_phospho_spak", U)
transporter = cell.stock(cytosol, "inactive_basolateral_nkcc1", U)
route = WnkSpak(wnk=client, idle=idle, kinase=kinase, transporter=transporter, marked=active,
                donor=atp_c, spent=adp_c)
parts: tuple[Component, ...] = (
    route,
    Access(pool=idle).named("spak_activation_access"),
    Access(pool=transporter).named("nkcc1_activation_access"),
    # Active SPAK is drawn by loss here and by RELT docking in l06_relt.
    # Its one policy sits here with its owner.
    Access(pool=kinase).named("active_spak_access"),
    synthesis(client, 0 * U / T, source="No continued WNK3 input after the KLHL2 pulse."),
    synthesis(idle, 0 * U / T, source="Optional resting kinase pulse."),
    synthesis(transporter, 0 * U / T, source="Optional inactive membrane cohort."),
    *(degradation(stock, 0.1 / T, source="Borrow active NKCC1 10 T residence.")
      for stock in (idle, kinase, transporter)),
)
start: dict[Stock, Quantity] = {idle: 0 * U, kinase: 0 * U, transporter: 0 * U}
