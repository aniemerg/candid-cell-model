"""R-HSA-156823. PMID 19535251 describes the human myeloid GAIT
complex. Supply a finite already assembled EPRS1, NSAP1, GAPDH and
phospho-L13a cohort only for that cell state, separate from free
enzymes and ribosomes. EPRS1 recognizes the RNA element and L13a
contacts eIF4G. PMID 17218275 supports exclusion of 43S while the
cap complex remains intact. Restrict capture to closed CP templates.
Each occupied message retains one scaffold and one inhibitor until
release. Earlier commitments proceed independently.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l05_cap import CapPartner
from runs.contributions.l06_cp_loop import loop
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class GAITCapture(CapPartner):
    source = (
        "R-HSA-156823. Borrow the other cap partner rates of 2/(U T) "
        "for association and 0.5/T for dissociation. The shared closed "
        "loop allocation also covers reopening and scanning."
    )


gait = cell.stock(cytosol, "assembled_phospho_l13a_gait", U)
bound = cell.stock(cytosol, "cp_closed_loop_gait", U)
parts: tuple[Component, ...] = (GAITCapture(cap=loop, partner=gait, occupied=bound),)
start: dict[Stock, Quantity] = {gait: 0 * U, bound: 0 * U}
