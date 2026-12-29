"""P23588. PMID 16763566, mammalian cell assays of Ser422 phosphorylation
and enhanced eIF3 association. As in l06_s6k2, interpret the accessory
cohort as limited by active eIF4B with permissive eIF4H. Do not infer
eIF4H phosphorylation. Capture one shared eIF3 until release or entry
into the existing CDC25C scan. Assume eIF4B departs on recruitment,
eIF3 on start recognition. This competes with MAP1B and CP loading.
Borrow 2/(U T) association and 0.5/T release from l05_eif3e and
the unit-input loading scale of l05_dhx29. Count each bound unit in
both factor balances, no extra phosphorylation at capture."""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from cellmodel import proportional, share
from runs.contributions.l05_dhx29 import licensed, scanning
from runs.contributions.l05_eif3e import assembled
from runs.contributions.l05_exchange import ready
from runs.contributions.l06_linear import accessory
from runs.contributions.translation import free


class AccessoryRecruitment(Component):
    source = __doc__
    bound: Stock = reads_amount(U)
    core: Stock = reads_amount(U)
    accessory: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    ready: Stock = reads_amount(U)
    licensed: Stock = reads_amount(U)
    scanning: Stock = reads_amount(U)
    ceiling = parameter(2 / T, nonnegative=True)
    access = share(bound, capacity=ceiling * bound, grant=proportional)
    binding = parameter(2 / (U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    loading = parameter(1 / (U * U * U * T), nonnegative=True)
    bind = cycle(rate=binding * accessory * core,
                 per_cycle=[spend(1, accessory), spend(1, core), form(1, bound)])
    split = cycle(rate=release * bound,
                  per_cycle=[spend(1, bound), form(1, accessory), form(1, core)])
    recruit = cycle(
        rate=loading * bound * free * ready * licensed,
        per_cycle=[spend(1, bound), spend(1, free), spend(1, ready), spend(1, licensed),
                   form(1, scanning), form(1, accessory)], publish_extent=True,
    )


bound = cell.stock(cytosol, "eif3_active_eif4b", U)
reaction = AccessoryRecruitment(
    bound=bound,
    core=assembled,
    accessory=accessory,
    free=free,
    ready=ready,
    licensed=licensed,
    scanning=scanning,
)
parts: tuple[Component, ...] = (reaction, )
start: dict[Stock, Quantity] = {
    bound: 0 * U,
}
