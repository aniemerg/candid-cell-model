"""R-HSA-5419271 PMIDs 22172991, 20186120 and 17803939.
Follow one canonical MT-CO2 stop pulse on intact unmarked message,
separate from l03_trmt61b ongoing translation. Share the stop across both forms of MTRF1L.
Interpret the black-box GTP cost through GFM2 recycling. Do not
assign hydrolysis of another GTP to the class I release factor.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions import l03_gfm2 as recycle, l03_trmt61b as mt
from runs.contributions.l03_gfm1 import release
from runs.contributions.l03_hemk1 import marked
from runs.contributions.l09_turnover import Access
from runs.contributions.l03_mtrf1 import NativeTermination
from runs.contributions.l12_mocs1 import gtp
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell


class Co2Termination(NativeTermination):
    source = (
        "Match native CO1 terminal pulse timing and permissive GTP "
        "dependence as assumptions. Include a departing E-site tRNA "
        "and a second P-site tRNA. Pool membrane insertion with "
        "release. Return the unmodified CO2 message on splitting."
    )


class MethylatedStop(Component):
    source = (
        "PMID 35260756. Extend the equal activity comparison "
        "from l03_hemk1 to canonical CO2. Preserve methylation "
        "through release. Share one post-termination splitting "
        "pathway, independent of the departing factor."
    )
    enzyme: Stock = reads_amount(U)
    terminal: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    post: Stock = reads_amount(U)
    chain: Stock = reads_amount(U)
    previous: Stock = reads_amount(U)
    gtp: Stock = reads_amount(U)
    binding = parameter(1 / (U * T), nonnegative=True)
    release = parameter(1 / T, nonnegative=True)
    bind = cycle(rate=binding * enzyme * terminal * gtp / (1 * U + gtp),
                 per_cycle=[move(1, terminal, bound), spend(1, enzyme)])
    terminate = cycle(rate=release * bound,
                      per_cycle=[move(1, bound, post), form(1, enzyme), form(1, chain),
                                 form(1, previous)], publish_extent=True)


occupied = cell.stock(matrix, "mt_co2_bound_methylated_mtrf1l", U)
terminal, bound, post, previous, trna = (
    cell.stock(matrix, "mt_co2_" + name, U)
    for name in ("terminal", "bound", "post", "previous", "trna")
)
parts: tuple[Component, ...] = (
    Access(pool=terminal).named("mt_co2_stop_access"),
    Access(pool=marked).named("methylated_mtrf1l_access"),
    MethylatedStop(enzyme=marked, terminal=terminal, bound=occupied, post=post,
                   chain=mt.protein2, previous=previous, gtp=gtp),
    Co2Termination(enzyme=release, terminal=terminal, bound=bound, post=post,
                   chain=mt.protein2, previous=previous, gtp=gtp, mrrf=recycle.mrrf,
                   loaded=recycle.loaded, held=recycle.held, small=mt.small,
                   message=mt.co2, trna=trna),
)
# At fixed terminal CO2 vary competing Arg stops. Compare COX20
# capture. Each release leaves one post particle until splitting.
start: dict[Stock, Quantity] = {s: 0 * U for s in (terminal, occupied, bound, post, previous, trna)}
