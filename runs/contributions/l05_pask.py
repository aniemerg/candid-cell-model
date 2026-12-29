"""Q96RG2, RHEA:17989. Mammalian glycogen synthase assays
(PMID 16275910) support direct inhibitory phosphorylation by PASK
(Ser640 in that report). Supply the active kinase fraction only for
a permissive state. Resolve competition for active GYG1-GYS1 with
AMPK while pooling inhibited states by function, without assigning
the same phosphosite. Model low allosteric rescue and one phosphate
per complex. Borrow basal AMPK 0.4/T at unit kinase and ATP. Each
transfer keeps one phosphate on synthase and releases one ADP."""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis
from runs.contributions.l10_glycogen import complex_gys1
from runs.contributions.l10_ampk import inhibited
from runs.contributions.l10_exchange import atp_c, adp_c


class PASInhibition(Component):
    source = __doc__
    active: Stock = reads_amount(U)
    target: Stock = reads_amount(U)
    inhibited: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    activity = parameter(0.4 / (U * U * T), nonnegative=True)
    inhibit = cycle(rate=activity * active * target * atp,
                    per_cycle=[spend(1, target), spend(1, atp), form(1, inhibited), form(1, adp)],
                    publish_extent=True)


active = cell.stock(cytosol, "active_pask", U)
reaction = PASInhibition(
    active=active,
    target=complex_gys1,
    inhibited=inhibited,
    atp=atp_c,
    adp=adp_c,
)
parts: tuple[Component, ...] = (reaction, *(
    process for enzyme in (active,) for process in (
        synthesis(enzyme, 0 * U / T, source="Optional activation pulse without replenishment."),
        degradation(enzyme, 0.1 / T, source="Assume slow loss with 10 T mean lifetime."),
    )
))
start: dict[Stock, Quantity] = {
    active: 0 * U,
}
