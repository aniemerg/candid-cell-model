"""P34925 PMID 15454084 mammalian Ryk-Frizzled coreception and
Dishevelled binding. Select available FZD8 and DVL2 as illustrative
family members. Assume concerted 1:1:1 capture of secreted lipidated
WNT3A and ordered release of DVL2 first. Borrow WNT8A unit encounter
scale and DVL2 2 T residence. No catalytic activity assigned to RYK.
Count the lipidated ligand and both receptors in each complex. Compare
NOTUM access, WNT3 priming and DVL2 left for PIP5K1B."""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from cellmodel import move
from runs.contributions.l03_porcn import outside
from runs.contributions.l06_wnt8a import fzd8
from runs.contributions.l06_dvl2 import free
from runs.contributions.l09_turnover import Access
from runs.contributions.l02_integrin_ii import MatrixContact


class RykAssembly(Component):
    source = __doc__
    ryk: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    ligand: Stock = reads_amount(U)
    frizzled: Stock = reads_amount(U)
    capture = parameter(1 / (U * U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    bind = cycle(rate=capture * ryk * ligand * frizzled,
                 per_cycle=[move(1, ryk, held), spend(1, ligand), spend(1, frizzled)],
                 publish_extent=True)
    release = cycle(rate=off * held,
                    per_cycle=[move(1, held, ryk), form(1, ligand), form(1, frizzled)])


ryk = cell.stock(cytosol, "surface_ryk", U)
held = cell.stock(cytosol, "wnt3a_ryk_fzd8", U)
assembled = cell.stock(cytosol, "wnt3a_ryk_fzd8_dvl2", U)
reaction = RykAssembly(
    ryk=ryk,
    held=held,
    ligand=outside,
    frizzled=fzd8,
)
parts: tuple[Component, ...] = (reaction, 
    MatrixContact(receptor=held, matrix=free, bound=assembled).named("ryk_dvl2"),
    Access(pool=held).named("ryk_coreceptor_access"),
)
start: dict[Stock, Quantity] = {
    assembled: 0 * U,
    ryk: 0 * U,
    held: 0 * U,
}
