"""Q969S9 RHEA:19669, PMIDs 19716793 and 33878294. Follow an intact
post-termination 55S carrying deacylated tRNA-Arg and message after
peptide release. This is separate from vacant GTPBP6 substrates.
GTP hydrolysis is dispensable for splitting in the mammalian system.
Hold GTP on the 39S complex until an assumed hydrolytic reset.

R-HSA-5419266 GFM2:GDP. The factor leaves the 39S subunit still
holding the GDP it made. It must shed that GDP before it can take
GTP again, and free matrix GDP of l03_mto1 can rebind the empty
factor. A high matrix GDP to GTP ratio therefore parks GFM2 off
the recycling path.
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
        "R-HSA-5419277. Assume separate reversible 1 T encounters "
        "and fast tRNA and message departure on splitting. Borrow unit "
        "input 1 T splitting and 1 T reset from GTPBP6. Buffer water. "
        "No exchange factor is known for GFM2. Assume GDP binds and "
        "leaves with the same 1/(U T) and 1/T as GTP, as the similar "
        "micromolar affinities of bacterial EF-G for both nucleotides "
        "suggest. Borrowed in kind; no measured human GFM2 constants."
    )
    factor: Stock = reads_amount(U)
    mrrf: Stock = reads_amount(U)
    loaded: Stock = reads_amount(U)
    primed: Stock = reads_amount(U)
    ribosome: Stock = reads_amount(U)
    trna: Stock = reads_amount(U)
    message: Stock = reads_amount(U)
    small: Stock = reads_amount(U)
    large: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    gtp: Stock = reads_amount(U)
    gdp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    capture = parameter(1 / (U * T), nonnegative=True)
    turnover = parameter(1 / T, nonnegative=True)
    load = cycle(rate=capture * factor * gtp,
                 per_cycle=[spend(1, factor), spend(1, gtp), form(1, loaded)])
    unload = cycle(rate=turnover * loaded,
                   per_cycle=[spend(1, loaded), form(1, factor), form(1, gtp)])
    bind = cycle(rate=capture * ribosome * mrrf,
                 per_cycle=[spend(1, ribosome), spend(1, mrrf), form(1, primed)])
    leave = cycle(rate=turnover * primed,
                  per_cycle=[spend(1, primed), form(1, ribosome), form(1, mrrf)])
    split = cycle(
        rate=capture * primed * loaded,
        per_cycle=[spend(1, primed), spend(1, loaded),
                   form(1, small), form(1, trna), form(1, message), form(1, held)],
        publish_extent=True,
    )
    reset = cycle(
        rate=turnover * held,
        per_cycle=[spend(1, held), form(1, large), form(1, spent), form(1, mrrf),
                   form(1, pi)], publish_extent=True,
    )
    shed = cycle(rate=turnover * spent,
                 per_cycle=[spend(1, spent), form(1, factor), form(1, gdp)], publish_extent=True)
    rebind = cycle(rate=capture * factor * gdp,
                   per_cycle=[spend(1, factor), spend(1, gdp), form(1, spent)])


active, mrrf, post, held, message = (
    cell.stock(matrix, name, U) for name in (
        "free_gfm2", "free_mrrf", "post_termination_55s_trna_arg",
        "gfm2_gtp_mrrf_39s", "released_post_termination_message",
    )
)
loaded = cell.stock(matrix, "gfm2_gtp", U)
primed = cell.stock(matrix, "mrrf_bound_post_termination_55s", U)
spent = cell.stock(matrix, "gfm2_gdp", U)
# Measured: non-dividing primary human hepatocyte half-lives (Mathieson et
# al., PMID 29449567, gene-level). GFM2 45.832 and 45.583 h (row 1771), MRRF
# 86.632 and 80.108 h (row 2795). Means on this file's 10 min per T clock.
# Only the free forms turn over; nucleotide- and ribosome-bound forms are
# short-lived states of the same chains.
gfm2_loss = 0.693147 / (45.7075 * 6 * T)
mrrf_loss = 0.693147 / (83.37 * 6 * T)
route = TerminationRecycling(
    primed=primed, loaded=loaded, spent=spent,
    factor=active, mrrf=mrrf, ribosome=post, trna=free, message=message, held=held,
    small=recycling.small, large=recycling.mature_large, gtp=recycling.gtp,
    gdp=recycling.gdp, pi=recycling.phosphate,
)
parts: tuple[Component, ...] = (
    route, Access(pool=active).named("gfm2_access"), Access(pool=mrrf).named("mrrf_access"),
    Access(pool=loaded).named("gfm2_gtp_access"), Access(pool=primed).named("mrrf_55s_access"),
    *(p for enzyme, loss, row in ((active, gfm2_loss, "1771"), (mrrf, mrrf_loss, "2795")) for p in (
        synthesis(enzyme, loss * (1 * U), source="Balance a unit free pool at the measured loss."),
        degradation(enzyme, loss, source="Measured hepatocyte half-life, PMID 29449567 row " + row + "."),
    )),
)
# At fixed post-termination input compare RARS2 charging and translation.
# Each released 28S corresponds to one held or returned 39S.
# The GDP form starts empty and fills from matrix GDP within about 1 T.
start: dict[Stock, Quantity] = {
    loaded: 0 * U, primed: 0 * U, active: 1 * U, mrrf: 1 * U, post: 0 * U, held: 0 * U,
    message: 0 * U, spent: 0 * U,
}
