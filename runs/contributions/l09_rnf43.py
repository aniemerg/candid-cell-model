"""Q68DV7, PMIDs 22575959 and 22895187. Restrict RNF43-dependent
Frizzled removal to an optional accessible WNT3A-FZD-LRP6 cohort.
Co-internalization of bound ligand and LRP6 is a hypothesis. Their
fates after endosomal sorting remain unresolved. Keep the returning
TPBG-sensitive cohort in l11_tpbg separate.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, move, parameter, reads_amount, spend
from runs.contributions.l03_lgr6 import engaged
from runs.contributions.l09_fem1a import donor
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class FrizzledWithdrawal(Component):
    source = (
        "One precharged package per effective Frizzled modification. "
        "Use 1 T transfer at unit ligase and donor. Assume a marked "
        "complex no longer recruits DVL3 and enters the sorted cohort "
        "over 2 T, matching basal l11_tpbg uptake. Only net active "
        "surface RNF43 after any R-spondin inhibition is supplied."
    )
    ligase: Stock = reads_amount(U)
    package: Stock = reads_amount(U)
    surface: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    sorted_pool: Stock = reads_amount(U)
    transfer = parameter(1 / (U * U * T), nonnegative=True)
    uptake = parameter(0.5 / T, nonnegative=True)
    tag = cycle(rate=transfer * ligase * package * surface,
                per_cycle=[move(1, surface, marked), spend(1, package)])
    enter = flow(source=marked, target=sorted_pool, rate=uptake * marked)


active = cell.stock(cytosol, "active_surface_rnf43", U)
marked = cell.stock(cytosol, "wnt3a_ub_fzd_lrp6", U)
internal = cell.stock(cytosol, "sorted_wnt3a_ub_fzd_lrp6", U)
parts: tuple[Component, ...] = (
    FrizzledWithdrawal(ligase=active, package=donor, surface=engaged, marked=marked, sorted_pool=internal),
    synthesis(active, 0 * U / T, source="Optional active surface pulse as for ZNRF3."),
    degradation(active, 0.1 / T, source="Borrow 10 T ZNRF3 lifetime."),
)
start: dict[Stock, Quantity] = {active: 0 * U, marked: 0 * U, internal: 0 * U}
