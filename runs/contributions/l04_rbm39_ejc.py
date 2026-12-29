"""PMID 23917022 supports MAGOHB participation in human NMD.
Test one persistent downstream junction on the RBM39 poison cohort.
Capture a MAGOHB:Y14 pair with staged EIF4A3 before export. Assume
one CASC3 joins after transit and first termination, with no second
reader debit. Remaining RNA uses the original unresolved route.
Compare MAGOHB at matched RBM39 precursor and CWC22 occupancy for
UPF3A/B use and free reader delivery. Count one new reader through
all three intermediates and downstream CASC3 and surveillance states.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount, spend
from runs.contributions import l04_rbm39 as cargo, l04_magohb as core, l04_casc3 as late
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus


class RetainedPoisonJunction(Component):
    source = (
        "Assume 1 T deposition at unit inputs and late capture as for "
        "CASC3. Hold RNA outside initiation until late capture."
    )
    pair: Stock = reads_amount(U)
    staged: Stock = reads_amount(U)
    poison: Stock = reads_amount(U)
    decorated: Stock = reads_amount(U)
    arrived: Stock = reads_amount(U)
    casc3: Stock = reads_amount(U)
    retained: Stock = reads_amount(U)
    deposition = parameter(1 / (U * U * T), nonnegative=True)
    capture = parameter(1 / (U * T), nonnegative=True)
    deposit = cycle(rate=deposition * poison * pair * staged,
                    per_cycle=[move(1, poison, decorated), spend(1, pair), spend(1, staged)])
    stabilize = cycle(rate=capture * arrived * casc3,
                      per_cycle=[move(1, arrived, retained), spend(1, casc3)], publish_extent=True)


decorated = cell.stock(nucleus, "rbm39_poison_magohb", U)
loaded = cell.stock(nucleus, "tap_rbm39_poison_magohb", U)
arrived = cell.stock(cytosol, "rbm39_poison_magohb", U)
parts: tuple[Component, ...] = (
    Access(pool=cargo.poison).named("rbm39_poison_access"),
    Access(pool=late.factor).named("casc3_arrival_access"),
    RetainedPoisonJunction(pair=core.pair, staged=core.staged, poison=cargo.poison, decorated=decorated,
                           arrived=arrived, casc3=late.factor, retained=late.retained),
    cargo.export.HostDelivery(nuclear=decorated, receptor=cargo.export.tap.pair,
                              loaded=loaded, message=arrived).named("rbm39_ejc_export"),
)
start: dict[Stock, Quantity] = {decorated: 0 * U, loaded: 0 * U, arrived: 0 * U}
