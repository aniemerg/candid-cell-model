"""Cytosolic t6A acquisition by a finite initiator tRNA cohort.

R03 CPX-2252 Description (ECO:0005547, inferred) gives the transfer from
TC-AMP. Nucleic Acids Res 50 (2022) 2223–2239, PMC8887486 Fig 1C:
reconstituted human KEOPS modifies human initiator tRNA-Met, unlike the
yeast enzyme with this substrate. Use the human complex as one active unit.
The assay supports substrate choice, not a cell-scale rate or an absolute
block on initiation. Background tRNA remains implicit in l05_exchange.

U and T are arbitrary. Assume low occupancy, with a starting fractional
transfer rate of 0.5/T at 0.25 U KEOPS and 1 U donor, so conversion and
recovery both occur within 4 T. The added cohort at 1 U would match the
baseline recruitment coefficient. Assume rapid reuse after start recognition,
with methionine charging implicit. No sequence or gene selectivity is modeled.
"""

from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, form, parameter, proportional, reads_amount,
    share, spend,
)
from runs import expression_inventory as ex
from runs.contributions import l05_exchange as fx, l05_readiness as rd, translation as tr
from runs.nuclear_inventory import cell


class Transfer(Component):
    source = "CPX-2252 and PMC8887486 Fig 1C. Count one AMP leaving per transfer."
    active: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    modified: Stock = reads_amount(U)
    released: Stock = reads_amount(U)
    efficiency = parameter(2 / (U * U * T), nonnegative=True)
    modify = cycle(
        rate=efficiency * active * substrate * donor,
        per_cycle=[spend(1, substrate), spend(1, donor), form(1, modified), form(1, released)],
        publish_extent=True,
    )


class InitiatorDelivery(Component):
    source = (
        "CPX-2716 Description. As in l05_exchange, charge factor recycling "
        "at recovery. Assume the added modified pool supports extra recruitment "
        "under a common illustrative 4/T ceiling on ready factor use."
    )
    ready: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    waiting: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    modified: Stock = reads_amount(U)
    ceiling = parameter(4 / T, nonnegative=True)
    access = share(ready, capacity=ceiling * ready, grant=proportional)
    loading = parameter(2 / (U * U * T), nonnegative=True)
    deliver = cycle(
        rate=loading * modified * ready * waiting,
        per_cycle=[spend(1, ready), spend(1, waiting), form(1, spent), form(1, free)],
        publish_extent=True,
    )


active = cell.stock(ex.cytosol, "active_keops", U)
donor = cell.stock(ex.cytosol, "tc_amp", U)
substrate = cell.stock(ex.cytosol, "initiator_trna_unmodified_a37", U)
modified = cell.stock(ex.cytosol, "initiator_trna_t6a", U)
released = cell.stock(ex.cytosol, "keops_amp_released", U)
transfer = Transfer(
    active=active, donor=donor, substrate=substrate, modified=modified, released=released,
)
delivery = InitiatorDelivery(
    ready=fx.ready, spent=fx.spent, waiting=rd.waiting, free=tr.free, modified=modified,
)
parts: tuple[Component, ...] = (transfer, delivery)
# For this closed 4 T assay hold the starting assembled enzyme fixed,
# absorbing balanced replacement and loss. No enzyme is spent on transfer.
# Supply the additional tRNA cohort only in the comparison.
start: dict[Stock, Quantity] = {
    active: 0.25 * U, donor: 1 * U, substrate: 0 * U, modified: 0 * U, released: 0 * U,
}
