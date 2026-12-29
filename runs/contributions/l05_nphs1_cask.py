"""Reactome R-HSA-373722. PMID 15331416 identifies CASK in
nephrin complexes in glomeruli and MDCK cells. Assume one effective
CASK contact per unclustered surface dimer and temporary exclusion
from KIRREL1 capture, without requiring direct binding or irreversible
loss. Use a short podocyte scaffold pulse independent of assembled
neuronal CASK-Mint1 cores. Hepatocyte protein half-lives do not
calibrate this pulse. Match MYO1C cargo association and 1 T dwell.
At fixed KIRREL1 input compare NCK1 recruitment. Count one dimer
per held unit and six motifs per downstream clustered dimer."""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from cellmodel import move
from runs.contributions.l12_nphs1 import dimer
from runs.contributions.l09_turnover import Access


class SlitScaffold(Component):
    source = __doc__
    scaffold: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    dimer: Stock = reads_amount(U)
    capture = parameter(1 / (U * T), nonnegative=True)
    release = parameter(1 / T, nonnegative=True)
    dock = cycle(rate=capture * dimer * scaffold,
                 per_cycle=[move(1, dimer, held), spend(1, scaffold)], publish_extent=True)
    return_pair = cycle(rate=release * held,
                        per_cycle=[move(1, held, dimer), form(1, scaffold)])


scaffold = cell.stock(cytosol, "free_podocyte_cask", U)
held = cell.stock(cytosol, "nphs1_dimer_cask", U)
reaction = SlitScaffold(
    scaffold=scaffold,
    held=held,
    dimer=dimer,
)
parts: tuple[Component, ...] = (reaction, Access(pool=dimer).named("nphs1_dimer_access"),)
start: dict[Stock, Quantity] = {
    scaffold: 0 * U,
    held: 0 * U,
}
