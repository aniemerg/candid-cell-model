"""Q96A33. Human ER PAT is an obligate CCDC47-Asterix heterodimer
(doi:10.1038/s41586-020-2624-y). PMID 36261522 places it with
BOS and GEL at multipass translocons. Model one PAT per competent
NOMO1 docking set as in l02_bos. Supply reserve sets lacking PAT
in place of equal completed capacity. Exclude these preassembled
BOS/GEL units from free NOMO pools. Association denotes functional
availability, without requiring a stable ribosome-free supercomplex.

Assume 1/T at unit partners like BOS recruitment. Only newly assembled
PAT is tracked here. After completion it remains in the reusable
docking set. Count CCDC47 across free, PAT, available and docked
states. Ignore turnover over the short loading pulse."""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from cellmodel import move
from runs.contributions.l02_bos import available


class PATAssembly(Component):
    source = __doc__
    ccdc47: Stock = reads_amount(U)
    asterix: Stock = reads_amount(U)
    pat: Stock = reads_amount(U)
    reserve: Stock = reads_amount(U)
    available: Stock = reads_amount(U)
    assembly = parameter(1 / (U * T), nonnegative=True)
    loading = parameter(1 / (U * T), nonnegative=True)
    pair = cycle(rate=assembly * ccdc47 * asterix,
                 per_cycle=[move(1, ccdc47, pat), spend(1, asterix)], publish_extent=True)
    equip = cycle(rate=loading * pat * reserve,
                  per_cycle=[move(1, reserve, available), spend(1, pat)], publish_extent=True)


ccdc47 = cell.stock(cytosol, "er_free_ccdc47", U)
asterix = cell.stock(cytosol, "er_free_asterix", U)
pat = cell.stock(cytosol, "er_available_pat", U)
reserve = cell.stock(cytosol, "er_nomo1_bos_gel_without_pat", U)
reaction = PATAssembly(
    ccdc47=ccdc47,
    asterix=asterix,
    pat=pat,
    reserve=reserve,
    available=available,
)
parts: tuple[Component, ...] = (reaction, )
start: dict[Stock, Quantity] = {
    ccdc47: 0 * U,
    asterix: 0 * U,
    pat: 0 * U,
    reserve: 0 * U,
}
