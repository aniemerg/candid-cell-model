"""OmniPath O00418/P13639. CaM-eEF2K writing at Thr56 belongs
to l10_eef2k. PMID 8386634: PP2C efficiently dephosphorylated
singly phosphorylated eEF2 in vitro. Model recovery of the
monophosphorylated forms, each conserving its lysine methylation
state. Return free translocation factor and one Pi. Buffer Mg and
water. Pool competent cytosolic PP2C sites without isoform assignment.

Assume equal competition at a 1 U apparent midpoint. Set saturating
turnover at 1/T like eEF2K, with 0.1 U phosphatase for slower
recovery. Use zero sites and supply for the kinase-only case."""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis
from cellmodel import move
from runs.contributions.l10_eef2k import blocked, both
from runs.contributions.l06_eef2 import active
from runs.contributions.l06_eef2kmt import modified
from runs.contributions.l10_nak import phosphate_c


class FactorRecovery(Component):
    source = __doc__
    enzyme: Stock = reads_amount(U)
    blocked: Stock = reads_amount(U)
    both: Stock = reads_amount(U)
    active: Stock = reads_amount(U)
    modified: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    turnover = parameter(1 / T, nonnegative=True)
    _rate = turnover * enzyme / (1 * U + blocked + both)
    restore = cycle(rate=_rate * blocked,
                    per_cycle=[move(1, blocked, active), form(1, pi)], publish_extent=True)
    retain_methyl = cycle(rate=_rate * both,
                          per_cycle=[move(1, both, modified), form(1, pi)], publish_extent=True)


enzyme = cell.stock(cytosol, "eef2_accessible_pp2c", U)
reaction = FactorRecovery(
    enzyme=enzyme,
    blocked=blocked,
    both=both,
    active=active,
    modified=modified,
    pi=phosphate_c,
)
parts: tuple[Component, ...] = (reaction, *(
    process for enzyme in (enzyme,) for process in (
        synthesis(enzyme, 0.01 * U / T, source="Assume balanced supply at 0.1 U active enzyme."),
        degradation(enzyme, 0.1 / T, source="Assume slow loss with 10 T mean lifetime."),
    )
))
start: dict[Stock, Quantity] = {
    enzyme: 0.1 * U,
}
