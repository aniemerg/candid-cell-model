"""Single import pulse of a KPNA1-recognized human nuclear cargo.

P52294, PMID 7892216 and review PMID 18657223 support the importin
alpha/beta pathway. Treat unmodified ER-accessible KPNB1 as a mobile
pool subject to competing PARP16 modification. Hypothesize location
exclusivity while committed to import. No change in transport activity
of modified receptor is inferred. Compare ADP-ribose transfer and
XPOT loading at equal cargo and varying KPNA1.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share, spend
from runs.contributions.l05_xpot import ran_gtp
from runs.contributions.l09_turnover import Access
from runs.contributions.l06_parp16 import target
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus


class KpnaOneImport(Component):
    source = (
        "Assume one adapter per recognized cargo and one beta receptor. "
        "Lump translocation and Ran-driven receptor release. Assume "
        "nuclear release factors permissive and stop before receptor "
        "recycling by the separate CSE1L route. Borrow XPOT 1 T scale at unit inputs for each step, "
        "allowing two beta receptor cohorts per T across both routes."
    )
    alpha: Stock = reads_amount(U)
    beta: Stock = reads_amount(U)
    cargo: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    ran: Stock = reads_amount(U)
    arrived: Stock = reads_amount(U)
    nuclear: Stock = reads_amount(U)
    complexed: Stock = reads_amount(U)
    binding = parameter(1 / (U * U * T), nonnegative=True)
    release = parameter(1 / (U * T), nonnegative=True)
    limit = parameter(2 / T, nonnegative=True)
    access = share(beta, capacity=limit * beta, grant=proportional)
    capture = cycle(rate=binding * alpha * beta * cargo,
                    per_cycle=[spend(1, alpha), spend(1, beta), move(1, cargo, bound)])
    enter = cycle(rate=release * bound * ran,
                  per_cycle=[move(1, bound, arrived), move(1, ran, complexed), form(1, nuclear)],
                  publish_extent=True)


alpha = cell.stock(cytosol, "free_kpna1", U)
cargo = cell.stock(cytosol, "kpna1_cargo", U)
bound = cell.stock(cytosol, "kpna1_kpnb1_cargo", U)
arrived = cell.stock(nucleus, "kpna1_cargo", U)
nuclear = cell.stock(nucleus, "free_kpna1", U)
complexed = cell.stock(nucleus, "kpnb1_ran_gtp", U)
route = KpnaOneImport(alpha=alpha, beta=target, cargo=cargo, bound=bound,
                      ran=ran_gtp, arrived=arrived, nuclear=nuclear, complexed=complexed)
parts: tuple[Component, ...] = (
    route,
    # RB1 (l11_rb1_import), LRRC59 (l01_lrrc59), phospho-GLI3
    # (l11_gli3_import) and this route all draw on free KPNA1. One policy
    # for them, owned here with the stock.
    Access(pool=alpha).named("free_kpna1_access"),
)
# Stable carrier cohort. Count bound in both carrier and cargo totals,
# complexed in KPNB1 and Ran totals. No extra cargo supplied by default.
start: dict[Stock, Quantity] = {s: 0 * U for s in (alpha, cargo, bound, arrived, nuclear, complexed)}


from runs.contributions.l09_turnover import Access as SharedDemand

# The same finite stock now serves multiple demands.
parts = (*parts,
    SharedDemand(pool=cargo).named("bl_l08_kpna1_cargo_access"),
)
