"""Q9ULT6, PMID 22575959. R-HSA-4641205 and R-HSA-4641246.

Use the existing RSPO2:LGR6 state as the ligase-recruiting complex.
Assume one occupied LGR6 recruits one ZNRF3 and retains ligand upon
withdrawal. Track the curated one-Ub event on ZNRF3 explicitly.
The unengaged ligase can instead commit surface LRP6 to removal.
This is an effective turnover route through an associated Frizzled,
without assigning direct ubiquitination to LRP6. Do not add another
positive multiplier to the existing LGR6 response.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, move, parameter, reads_amount, spend
from runs.contributions.l02_dkk1 import receptor
from runs.contributions.l03_lgr6 import occupied
from runs.contributions.l09_fem1a import donor
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class LigaseWithdrawal(Component):
    source = (
        "Borrow LGR6 binding and escape scales. One precharged package "
        "per Ub event or receptor turnover commitment. Assume surface "
        "withdrawal in 1 T, permissive trafficking, no return during "
        "the pulse. Use the FEM1A transfer scale at unit donor."
    )
    active: Stock = reads_amount(U)
    spondin: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    internal: Stock = reads_amount(U)
    lrp: Stock = reads_amount(U)
    removed: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    encounter = parameter(1 / (U * T), nonnegative=True)
    escape = parameter(0.5 / T, nonnegative=True)
    transfer = parameter(1 / (U * T), nonnegative=True)
    withdrawal = parameter(1 / T, nonnegative=True)
    clearance = parameter(1 / (U * U * T), nonnegative=True)
    bind = cycle(rate=encounter * spondin * active,
                 per_cycle=[move(1, spondin, bound), spend(1, active)])
    detach = cycle(rate=escape * bound,
                   per_cycle=[move(1, bound, spondin), form(1, active)])
    tag = cycle(rate=transfer * bound * donor,
                per_cycle=[move(1, bound, marked), spend(1, donor)])
    enter = flow(source=marked, target=internal, rate=withdrawal * marked)
    remove = cycle(rate=clearance * active * lrp * donor,
                   per_cycle=[move(1, lrp, removed), spend(1, donor)], publish_extent=True)


active = cell.stock(cytosol, "surface_znrf3", U)
bound = cell.stock(cytosol, "rspo2_lgr6_znrf3", U)
marked = cell.stock(cytosol, "rspo2_lgr6_ub_znrf3", U)
internal = cell.stock(cytosol, "internal_rspo2_lgr6_ub_znrf3", U)
removed = cell.stock(cytosol, "znrf3_removed_lrp6", U)
route = LigaseWithdrawal(active=active, spondin=occupied, bound=bound, marked=marked,
                         internal=internal, lrp=receptor, removed=removed, donor=donor)
parts: tuple[Component, ...] = (
    route, Access(pool=occupied).named("rspo2_lgr6_access"),
    Access(pool=active).named("znrf3_access"), Access(pool=bound).named("bound_znrf3_access"),
    synthesis(active, 0 * U / T, source="Optional delivered surface ligase pulse."),
    degradation(active, 0.1 / T, source="Assume 10 T lifetime of free surface ligase."),
)
# Compare DKK1 occupancy. Include removed in LRP6 totals and each
# ternary complex in ZNRF3, ligand and LGR6 totals.
start: dict[Stock, Quantity] = {s: 0 * U for s in (active, bound, marked, internal, removed)}
