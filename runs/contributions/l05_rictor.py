"""Q6R327 and human mTORC2 structure/co-IP (PMC5951902) support
RICTOR contact with SIN1. Assume free partners can form an exchangeable
pair, counting one per mTOR-MLST8 half-complex as in l09_traf2.
Keep ribosome association permissive (PMID 21376236). Pair formation
restores the opportunity for MLST8 capture before ubiquitination
and supplies the active kinase used for AKT1 Ser473 transfer.
No independent kinase production. Vary optional free RICTOR at fixed
SIN1, counting both partners through mTORC2 assembly and loss.

Borrow the 1/(U T) encounter and 0.2/T exchange scales from core
binding. Take 2/T access across dissociation and core capture.
Ignore unassembled partner turnover in this short pulse."""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from cellmodel import move, share, proportional
from runs.contributions.l09_traf2 import partners


class RictorPair(Component):
    source = __doc__
    rictor: Stock = reads_amount(U)
    sin1: Stock = reads_amount(U)
    partners: Stock = reads_amount(U)
    capture = parameter(1 / (U * T), nonnegative=True)
    off = parameter(0.2 / T, nonnegative=True)
    limit = parameter(2 / T, nonnegative=True)
    access = share(partners, capacity=limit * partners, grant=proportional)
    bind = cycle(rate=capture * rictor * sin1,
                 per_cycle=[move(1, rictor, partners), spend(1, sin1)], publish_extent=True)
    release = cycle(rate=off * partners,
                    per_cycle=[move(1, partners, rictor), form(1, sin1)])


rictor = cell.stock(cytosol, "free_rictor", U)
sin1 = cell.stock(cytosol, "free_sin1", U)
reaction = RictorPair(
    rictor=rictor,
    sin1=sin1,
    partners=partners,
)
parts: tuple[Component, ...] = (reaction, )
start: dict[Stock, Quantity] = {
    rictor: 0 * U,
    sin1: 0 * U,
}
