"""R-HSA-170026, PMID 37336486. Human ATP-bound UCP1.
Resolve reversible purine occupancy on the cytosolic side of the
brown adipocyte inner membrane. Interpret l04_ebf2 conductance
as residual activity of unoccupied carriers with other ligands
buffered. Only the existing leak spends gradient equivalents.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l04_ebf2 import active
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_exchange import atp_c
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell


class UcpOccupancy(Component):
    source = (
        "One nucleotide per carrier. Approximate IMS free ATP by "
        "cytosolic ATP with rapid outer exchange and fixed magnesium "
        "speciation. Assume unit encounter and 1 T residence, shorter "
        "than the 10 T protein lifetime. No ATP hydrolysis."
    )
    carrier: Stock = reads_amount(U)
    ligand: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    on = parameter(1 / (U * T), nonnegative=True)
    off = parameter(1 / T, nonnegative=True)
    bind = cycle(rate=on * carrier * ligand,
                 per_cycle=[move(1, carrier, held), spend(1, ligand)])
    release = cycle(rate=off * held,
                    per_cycle=[move(1, held, carrier), form(1, ligand)], publish_extent=True)


held = cell.stock(matrix, "ucp1_ims_atp", U)
parts: tuple[Component, ...] = (
    UcpOccupancy(carrier=active, ligand=atp_c, held=held),
    Access(pool=active).named("ucp1_unoccupied_access"),
)
# At fixed EBF2 pulse compare gradient use by ATP synthase and
# free UCP1. Count bound carriers with total UCP1 and add held
# ATP to cytosolic adenylate accounting. No basal UCP1 supply.
start: dict[Stock, Quantity] = {held: 0 * U}
