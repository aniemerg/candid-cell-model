"""RPAP2 occupancy makes free nuclear polymerase temporarily unavailable.

Q8IXW5. PMID 30118681 concerns IRE1 phosphorylation. It does not
justify a catalytic step on the terminating POLR2A Ser5 stock here.
Use instead the direct nuclear checkpoint from PMID 35476980. Human
RPAP2-Pol II structures and initiation assays support exclusion of
TFIIF engagement independently of proposed CTD phosphatase activity.

Compare 0 and 0.5 U competent RPAP2 at equal Mediator and open sites.
Follow free and HNRNPU-associated polymerase, pause entry and shared
transcript output. Include each held unit once in the polymerase total
and once in RPAP2 accounting. Released Pol II returns to the existing
free pool. No effect on cytosolic assembly or phosphate balance.
"""

from cellmodel import Component, Quantity, Stock, T, U
from runs import accessibility as ac, protein_turnover as pt
from runs.contributions.l07_hmgn3 import NucleosomeContact
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.nuclear_inventory import cell, nucleus


class RpapContact(NucleosomeContact):
    source = (
        "PMID 35476980. One RPAP2 per Pol II. Borrow 1/(U T) association "
        "from l04_hnrnpu and assume 2 T residence with protection from "
        "turnover until release. No initiation while held."
    )


free = cell.stock(nucleus, "free_rpap2", U)
bound = cell.stock(nucleus, "rpap2_pol_ii", U)
start: dict[Stock, Quantity] = {free: 0 * U, bound: 0 * U}
contact = RpapContact(reader=free, free=ac.free, bound=bound)
parts: tuple[Component, ...] = (
    contact, RemodelerAccess(pool=free).named("rpap2_access"),
    pt.synthesis(free, 0 * U / T, source="Optional nuclear RPAP2 import."),
    pt.degradation(free, 0.1 / T, source="Borrow free TFIIB 10 T mean lifetime."),
)
