"""PMID 18984161. One pICln holds SmD1:D2 and SmE:F:G in a
6S intermediate unavailable for direct RNA binding. Resolve an
additional chaperoned route alongside the existing effective U4
capture. SMN displaces pICln before accepting Gemin5-presented RNA.
Assume mature Sm inputs without charging another methyl transfer.

Compare matched U4, EFG and SMN inputs at limiting or plentiful
pICln. Follow methylosome allocation and available SMN. Count one
SmE in each 6S intermediate, SMN pentamer and resulting U4. Only
6S retains pICln. Existing U4 accommodation owns the ATP charge.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions import l04_clns1a as mep, l04_u4_sm as u4
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class SmChaperone(Component):
    source = "Assume 1 T six-S assembly and RNA acceptance at unit inputs and 1 T transfer at 0.25 U SMN."
    adaptor: Stock = reads_amount(U)
    early: Stock = reads_amount(U)
    efg: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    machine: Stock = reads_amount(U)
    loaded: Stock = reads_amount(U)
    carrier: Stock = reads_amount(U)
    presented: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    capture = parameter(1 / (U * U * T), nonnegative=True)
    handoff = parameter(4 / (U * T), nonnegative=True)
    binding = parameter(1 / (U * T), nonnegative=True)
    assemble = cycle(rate=capture * adaptor * early * efg,
                     per_cycle=[move(1, adaptor, held), spend(1, early), spend(1, efg)])
    transfer = cycle(rate=handoff * held * machine,
                     per_cycle=[move(1, machine, loaded), move(1, held, adaptor)])
    accept = cycle(rate=binding * loaded * presented,
                   per_cycle=[move(1, presented, bound), spend(1, loaded), form(1, carrier)], publish_extent=True)


held = cell.stock(cytosol, "picln_six_s", U)
loaded = cell.stock(cytosol, "smn_five_sm_from_picln", U)
parts: tuple[Component, ...] = (
    Access(pool=u4.presented).named("gemin5_pre_u4_access"),
    SmChaperone(adaptor=mep.adaptor, early=u4.early, efg=u4.trimer, held=held, machine=u4.smn,
                loaded=loaded, carrier=u4.gemin5, presented=u4.presented, bound=u4.bound),
)
start: dict[Stock, Quantity] = {held: 0 * U, loaded: 0 * U}
