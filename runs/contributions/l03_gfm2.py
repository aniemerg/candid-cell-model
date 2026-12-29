"""Q969S9 RHEA:19669, PMIDs 19716793 and 33878294. Follow an intact
post-termination 55S carrying deacylated tRNA-Arg and message after
peptide release. This is separate from vacant GTPBP6 substrates.
GTP hydrolysis is dispensable for splitting in the mammalian system.
Hold GTP on the 39S complex until an assumed hydrolytic reset.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions import l03_gtpbp6 as recycling
from runs.contributions.l03_rars2 import free
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class TerminationRecycling(Component):
    source = (
        "Assume one MRRF and one GFM2, dilute simultaneous occupancy "
        "and fast tRNA and message departure on splitting. Borrow unit "
        "input 1 T splitting and 1 T reset from GTPBP6. Buffer water."
    )
    factor: Stock = reads_amount(U)
    mrrf: Stock = reads_amount(U)
    ribosome: Stock = reads_amount(U)
    trna: Stock = reads_amount(U)
    message: Stock = reads_amount(U)
    small: Stock = reads_amount(U)
    large: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    gtp: Stock = reads_amount(U)
    gdp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    capture = parameter(1 / (U * U * U * T), nonnegative=True)
    turnover = parameter(1 / T, nonnegative=True)
    split = cycle(
        rate=capture * ribosome * mrrf * factor * gtp,
        per_cycle=[spend(1, ribosome), spend(1, mrrf), spend(1, factor), spend(1, gtp),
                   form(1, small), form(1, trna), form(1, message), form(1, held)],
        publish_extent=True,
    )
    reset = cycle(
        rate=turnover * held,
        per_cycle=[spend(1, held), form(1, large), form(1, factor), form(1, mrrf),
                   form(1, gdp), form(1, pi)], publish_extent=True,
    )


active, mrrf, post, held, message = (
    cell.stock(matrix, name, U) for name in (
        "free_gfm2", "free_mrrf", "post_termination_55s_trna_arg",
        "gfm2_gtp_mrrf_39s", "released_post_termination_message",
    )
)
route = TerminationRecycling(
    factor=active, mrrf=mrrf, ribosome=post, trna=free, message=message, held=held,
    small=recycling.small, large=recycling.mature_large, gtp=recycling.gtp,
    gdp=recycling.gdp, pi=recycling.phosphate,
)
parts: tuple[Component, ...] = (
    route, Access(pool=active).named("gfm2_access"), Access(pool=mrrf).named("mrrf_access"),
    *(p for enzyme in (active, mrrf) for p in (
        synthesis(enzyme, 0.1 * U / T, source="Assume unit free pool maintenance."),
        degradation(enzyme, 0.1 / T, source="Borrow GTPBP6 free lifetime of 10 T."),
    )),
)
# At fixed post-termination input compare RARS2 charging and translation.
# Each released 28S corresponds to one held or returned 39S.
start: dict[Stock, Quantity] = {active: 1 * U, mrrf: 1 * U, post: 0 * U, held: 0 * U, message: 0 * U}
