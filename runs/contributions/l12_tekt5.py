"""Q96M29. PMC10948200 resolves multiple TEKT5 arrangements in
mammalian sperm doublets. doi:10.1038/s41467-026-69714-4 places
the extra filaments adjacent to the TEKT1-4 bundle. Track one local
contact equivalent only, with the remaining TEKT5 sites unresolved.
Restrict this input to a flagellar context.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l04_tektip1 import factor
from runs.contributions.l08_dynein2 import cilium
from runs.contributions.l09_turnover import Access
from runs.contributions.l12_tekt3 import exposed, protected
from runs.nuclear_inventory import cell


class AdjacentFilament(Component):
    source = (
        "Assume local TEKT5 departure before TEKT3 exchange. Allow "
        "independent TEKTIP1 turnover on TEKT3 in either state. "
        "Copy l12_tekt3 unit encounter in 1 T and 10 T residence. "
        "No direct TEKT5 to TEKTIP1 affinity assigned."
    )
    free: Stock = reads_amount(U)
    ribbon: Stock = reads_amount(U)
    guarded: Stock = reads_amount(U)
    adjacent: Stock = reads_amount(U)
    both: Stock = reads_amount(U)
    protector: Stock = reads_amount(U)
    bind = parameter(1 / (U * T), nonnegative=True)
    off = parameter(0.1 / T, nonnegative=True)
    join = cycle(rate=bind * ribbon * free,
                 per_cycle=[move(1, ribbon, adjacent), spend(1, free)])
    separate = cycle(rate=off * adjacent,
                     per_cycle=[move(1, adjacent, ribbon), form(1, free)])
    join_guarded = cycle(rate=bind * guarded * free,
                         per_cycle=[move(1, guarded, both), spend(1, free)], publish_extent=True)
    separate_guarded = cycle(rate=off * both,
                             per_cycle=[move(1, both, guarded), form(1, free)])
    protect = cycle(rate=bind * adjacent * protector,
                    per_cycle=[move(1, adjacent, both), spend(1, protector)])
    uncover = cycle(rate=off * both,
                    per_cycle=[move(1, both, adjacent), form(1, protector)])


free, adjacent, both = (cell.stock(cilium, key, U) for key in (
    "available_tekt5", "tekt1_4_with_tekt5", "tekt1_4_with_tekt5_tektip1",
))
parts: tuple[Component, ...] = (
    AdjacentFilament(free=free, ribbon=exposed, guarded=protected, adjacent=adjacent,
                     both=both, protector=factor),
    Access(pool=free).named("tekt5_access"),
    Access(pool=protected).named("tekt5_protected_ribbon_access"),
    Access(pool=adjacent).named("tekt5_adjacent_access"),
    Access(pool=both).named("tekt5_both_access"),
)
# Compare free TEKT3 return across TEKT5 inputs. Include adjacent and
# both in each tektin balance and only both in added TEKTIP1 retention.
start: dict[Stock, Quantity] = {free: 0 * U, adjacent: 0 * U, both: 0 * U}
