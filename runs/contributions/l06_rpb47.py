"""Reconstitute a reserved nuclear Pol II cohort. Count a ten-subunit
core and one each of RPB4 and RPB7 per newly available polymerase,
including RPAP2-held molecules and all later transcription states.
Pre-existing free polymerase already contains a stalk.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs import accessibility as ac
from runs.contributions.l09_turnover import Access
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import synthesis, degradation


class PolIIStalk(Component):
    source = (
        "UniProt P62487 and O15514, human 12-subunit Pol II. Restrict "
        "to conventional initiation-competent complexes. Assume available "
        "nuclear cores can accept prepaired RPB4/7. Borrow RPAP2 encounter "
        "1/(U T) and 0.5/T release for isolated stalk only. Completed "
        "polymerase retains both partners over the transcription pulse."
    )
    rpb4: Stock = reads_amount(U)
    rpb7: Stock = reads_amount(U)
    pair: Stock = reads_amount(U)
    ten: Stock = reads_amount(U)
    complete: Stock = reads_amount(U)
    binding = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    pair_up = cycle(rate=binding * rpb4 * rpb7, per_cycle=[move(1, rpb4, pair), spend(1, rpb7)])
    separate = cycle(rate=release * pair, per_cycle=[move(1, pair, rpb4), form(1, rpb7)])
    assemble = cycle(rate=binding * pair * ten,
                     per_cycle=[move(1, ten, complete), spend(1, pair)], publish_extent=True)


rpb4, rpb7, stalk, core = (
    cell.stock(nucleus, name, U) for name in (
        "free_polr2d", "free_polr2g", "pol_ii_rpb4_rpb7", "pol_ii_ten_subunit_core",
    )
)
parts: tuple[Component, ...] = (
    PolIIStalk(rpb4=rpb4, rpb7=rpb7, pair=stalk, ten=core, complete=ac.free),
    Access(pool=stalk).named("pol_ii_stalk_access"),
    *(rule for stock, name in ((rpb4, "rpb4"), (rpb7, "rpb7")) for rule in (
        Access(pool=stock).named(name + "_access"),
        synthesis(stock, 0 * U / T, source="Optional nuclear replenishment of free stalk subunits."),
        degradation(stock, 0.1 / T, source="Borrow RPAP2 free lifetime of 10 T."),
    )),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (rpb4, rpb7, stalk, core)}
