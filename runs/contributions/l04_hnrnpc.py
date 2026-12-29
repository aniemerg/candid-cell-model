"""P07910, PMIDs 22461616 and 36620872. Assume the spliced
Am reporter subset has an accessible long region near its CBC.
Reserve one C1/C2 tetramer (3:1) per occupied message, excluding
PHAX. Allow an unproductive PHAX encounter on unprotected cargo,
without declaring CRM1 transport of mRNA. Assume rapid exchange of
unmodified pore C1 with the nucleoplasm only for this supplied cohort.
No binding preference assigned to SUMO beyond exclusive allocation.

Compare equal C1 and CBC-Am with 0 or 1 U C2 for PHAX availability
to U2 export and C1 sumoylation. Count three C1 per protected RNA and
one CBC on either intermediate. TREX handoff releases the tetramer.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions import l04_phax as sn, l04_trex_loading as trex, l08_hnrnpc as pore
from runs.contributions.l09_turnover import Access
from runs.nuclear_inventory import cell, nucleus


class CapClassification(Component):
    source = (
        "Borrow 1 T TREX capture and release at unit partners. Assume "
        "cooperative C1 assembly in the dilute limit and one PHAX site."
    )
    cargo: Stock = reads_amount(U)
    first: Stock = reads_amount(U)
    second: Stock = reads_amount(U)
    occupied: Stock = reads_amount(U)
    phax: Stock = reads_amount(U)
    stalled: Stock = reads_amount(U)
    scaffold: Stock = reads_amount(U)
    loaded: Stock = reads_amount(U)
    binding = parameter(1 / (U * U * U * U * T), nonnegative=True)
    _eligible = trex.recruitment.eligible * cargo
    capture = cycle(
        rate=binding * first * first * first * second * _eligible,
        per_cycle=[spend(3, first), spend(1, second), move(1, cargo, occupied)],
    )
    detach = cycle(rate=trex.recruitment.release * occupied,
                   per_cycle=[move(1, occupied, cargo), form(3, first), form(1, second)])
    transfer = cycle(rate=trex.recruitment.capture * scaffold * occupied,
                     per_cycle=[move(1, occupied, loaded), spend(1, scaffold),
                                form(3, first), form(1, second)], publish_extent=True)
    pause = cycle(rate=trex.recruitment.capture * _eligible * phax,
                  per_cycle=[move(1, cargo, stalled), spend(1, phax)])
    restore = cycle(rate=trex.recruitment.release * stalled,
                    per_cycle=[move(1, stalled, cargo), form(1, phax)])


second = cell.stock(nucleus, "available_hnrnpc2", U)
occupied = cell.stock(nucleus, "cbc_am_hnrnpc_tetramer", U)
stalled = cell.stock(nucleus, "phax_cbc_am_long", U)
parts: tuple[Component, ...] = (
    Access(pool=pore.c1).named("hnrnpc1_access"),
    Access(pool=occupied).named("hnrnpc_tetramer_access"),
    CapClassification(cargo=trex.cbc.bound, first=pore.c1, second=second, occupied=occupied,
                      phax=sn.phax, stalled=stalled, scaffold=trex.free, loaded=trex.bound),
)
start: dict[Stock, Quantity] = {second: 0 * U, occupied: 0 * U, stalled: 0 * U}
