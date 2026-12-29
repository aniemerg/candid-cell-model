"""Q13467. PMC11231576 Fig 2, surface FZD5 loss with RNF43.
PMC8205236, WNT3A binding to human FZD paralogues in HEK293.
Use an optional FZD5 pool lacking LRP6, separate from l03_lgr6
engaged receptor. Only free FZD5 is accessible to RNF43 here.
Compare extracellular ligand remaining for LRP6 recruitment at
fixed NOTUM. Count marked and sorted receptor in the FZD5 total.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l03_porcn import outside
from runs.contributions.l09_rnf43 import FrizzledWithdrawal, active, donor
from runs.contributions.l09_turnover import Access
from runs.contributions.l12_tgfb1i1 import InhibitorBinding
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class FZD5Capture(InhibitorBinding):
    source = (
        "One WNT3A per receptor. Assume encounter 1/(U T) and "
        "release 0.5/T as in l03_lgr6. No absolute ligand scale."
    )


class FZD5Removal(FrizzledWithdrawal):
    source = (
        "Borrow l09_rnf43 one donor package per commitment, "
        "1 T marking at unit inputs and 2 T mean uptake. Keep "
        "ligase available. Tag stoichiometry unresolved."
    )


free, bound, marked, sorted_pool = (cell.stock(cytosol, name, U) for name in (
    "surface_fzd5", "wnt3a_fzd5", "marked_fzd5", "sorted_fzd5",
))
parts: tuple[Component, ...] = (
    FZD5Capture(inhibitor=free, partner=outside, bound=bound),
    FZD5Removal(ligase=active, package=donor, surface=free, marked=marked, sorted_pool=sorted_pool),
    Access(pool=free).named("surface_fzd5_access"),
    synthesis(free, 0 * U / T, source="Optional surface receptor supply."),
    degradation(free, 0.1 / T, source="Borrow 10 T surface lifetime from RNF43."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (free, bound, marked, sorted_pool)}
