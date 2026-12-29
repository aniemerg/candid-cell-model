"""Q9BUV8, Q9UM00, PMID 36261522. Model ER OPTI and TMCO1
as one GEL heterodimer. Exclude mitochondrial RAB5IF. Draw from
the same prelocalized free TMCO1 chains as l11_tmco1 before pore
assembly. Assume mutually exclusive availability during this pulse.
Supply bare BOS in place of the corresponding l05_ccdc47 reserve.
Only after GEL addition does PAT loading confer docking competence.

Compare ER calcium and multipass ribosome release at equal TMCO1
with increasing OPTI. Count four chains per pore and one per GEL,
reserve or completed docking set. Borrow PAT pairing and loading
rates of 1/(U T), retaining the recruited partners over this pulse."""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from cellmodel import move
from runs.contributions.l11_tmco1 import free
from runs.contributions.l05_ccdc47 import reserve


class GelAssembly(Component):
    source = __doc__
    opti: Stock = reads_amount(U)
    gel: Stock = reads_amount(U)
    bos: Stock = reads_amount(U)
    tmco1: Stock = reads_amount(U)
    reserve: Stock = reads_amount(U)
    association = parameter(1 / (U * T), nonnegative=True)
    load = parameter(1 / (U * T), nonnegative=True)
    pair = cycle(rate=association * opti * tmco1,
                 per_cycle=[move(1, opti, gel), spend(1, tmco1)], publish_extent=True)
    equip = cycle(rate=load * gel * bos,
                  per_cycle=[move(1, bos, reserve), spend(1, gel)], publish_extent=True)


opti = cell.stock(cytosol, "er_free_rab5if", U)
gel = cell.stock(cytosol, "er_available_gel", U)
bos = cell.stock(cytosol, "er_nomo1_bos_without_gel_pat", U)
reaction = GelAssembly(
    opti=opti,
    gel=gel,
    bos=bos,
    tmco1=free,
    reserve=reserve,
)
parts: tuple[Component, ...] = (reaction, )
start: dict[Stock, Quantity] = {
    opti: 0 * U,
    gel: 0 * U,
    bos: 0 * U,
}
