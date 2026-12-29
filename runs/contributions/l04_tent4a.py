"""One guanosine interruption on an illustrative ACTB tail subset.

Q5XG87 GO:0070568 (IMP 478797), GO:0060212 and cytoplasm EXP 478819.
Purified TENT4 proteins and human cells (PMID 30026317) support a
single G slowing CCR4-NOT. Assume a cytosolic active pool and ACTB as
a teaching substrate. Omit adenosine additions and TENT4B. Neither
ACTB specificity nor a magnitude of protection is inferred.

Count marked templates within active RNA, retaining their translation.
The existing inactivation flow remains the only transfer to inactive RNA.
Its hazard is unchanged on unmarked RNA and halved on marked RNA. Charge
one shared GTP and release one PPi per new mark. Move the incorporated
G to a retired pool on inactivation, without presuming immediate salvage.
At unit enzyme and donor, assume marking competes with 0.25/T shortening.
"""
from cellmodel import (
    Component, Flow, Quantity, Stock, T, U, control, cycle, flow, form, function, parameter,
    reads_amount, reads_flow, spend,
)
from runs.contributions import l10_cyclase as donor, translation as tr
from runs.expression_inventory import actb_mrna, cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


@function(units_of="message")
def unmarked(message: Quantity, protected: Quantity) -> Quantity:
    return message - protected if message.value > protected.value else 0 * U


class MixedTail(Component):
    source = "Q5XG87. Use one G mark per active template, lost only upon shortening."
    enzyme: Stock = reads_amount(U)
    message: Stock = reads_amount(U)
    protected: Stock = reads_amount(U)
    retired: Stock = reads_amount(U)
    gtp: Stock = reads_amount(U)
    ppi: Stock = reads_amount(U)
    shortening: Flow = reads_flow(U / T)
    activity = parameter(0.25 / (U * U * T), nonnegative=True)
    residual = parameter(0.5, within=(0, 1))
    add = cycle(
        rate=activity * enzyme * gtp * unmarked.of(message, protected),
        per_cycle=[spend(1, gtp), form(1, ppi), form(1, protected)], publish_extent=True,
    )
    _slow = tr.actb_decay.shortening * residual * protected
    shorten = control(
        target=shortening, replace=tr.actb_decay.shortening * unmarked.of(message, protected) + _slow,
    )
    retire = flow(source=protected, target=retired, rate=_slow)


active = cell.stock(cytosol, "active_tent4a", U)
protected = cell.stock(cytosol, "actb_tail_g", U)
retired = cell.stock(cytosol, "retired_actb_tail_g", U)
tail = MixedTail(
    enzyme=active, message=actb_mrna, protected=protected, retired=retired,
    gtp=donor.gtp, ppi=donor.ppi, shortening=tr.actb_decay.inactivate,
)
parts: tuple[Component, ...] = (
    tail,
    synthesis(active, 0.1 * U / T, source="Assume effective supply matching initial retirement."),
    degradation(active, 0.1 / T, source="Assumed 10 T lifetime, longer than mean message life."),
)
start: dict[Stock, Quantity] = {active: 1 * U, protected: 0 * U, retired: 0 * U}
