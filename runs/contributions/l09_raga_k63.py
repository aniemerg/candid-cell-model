"""R-HSA-8938815, PMID 25936802. Retain the nutrient-limited
GDP-RagA setting of l09_raga. Use UBE2N:UBE2V1 as a K63-capable
cytosolic donor. With no UBE2D input the explicit branch uses
12 such donors. Allow the existing D3-compatible priming alternative
to feed the same mono-Ub intermediate. Track total occupancy across
the four annotated lysines, leaving topology per site unresolved.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l06_gator import gator1
from runs.contributions.l09_raga import pair, primed, ligase
from runs.contributions.l09_ube2v1 import charged, idle
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class RagTransfer(Component):
    source = (
        "Assume donor exchange on retained GDP-RagA and 1 T per "
        "transfer at unit charged E2. Return both E2 partners as "
        "their intact assembly. Aggregate binding and transfer."
    )
    prior: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    empty: Stock = reads_amount(U)
    following: Stock = reads_amount(U)
    activity = parameter(1 / (U * T), nonnegative=True)
    extend = cycle(rate=activity * prior * donor,
                   per_cycle=[move(1, prior, following), move(1, donor, empty)])


class RagRecruitment(Component):
    source = (
        "Return RNF152 after 1 T for reuse on Rheb. Assume GATOR1 "
        "recognition at 1/(U T), 2 T residence. GDP already bound, "
        "so do not debit GTP again or infer hydrolysis on this client."
    )
    completed: Stock = reads_amount(U)
    ligase: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    gap: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    release = parameter(1 / T, nonnegative=True)
    association = parameter(1 / (U * T), nonnegative=True)
    escape = parameter(0.5 / T, nonnegative=True)
    detach = cycle(rate=release * completed, per_cycle=[move(1, completed, marked), form(1, ligase)])
    bind = cycle(rate=association * marked * gap,
                 per_cycle=[move(1, marked, bound), spend(1, gap)], publish_extent=True)
    dissociate = cycle(rate=escape * bound, per_cycle=[move(1, bound, marked), form(1, gap)])


extra = tuple(cell.stock(cytosol, f"rnf152_raga_gdp_{i}ub", U) for i in range(2, 13))
chain = (pair, primed, *extra)
marked = cell.stock(cytosol, "raga_gdp_k63_polyub", U)
bound = cell.stock(cytosol, "gator1_raga_gdp_k63_polyub", U)
parts: tuple[Component, ...] = (
    *(RagTransfer(prior=a, following=b, donor=charged, empty=idle).named(f"raga_ub_{i}")
      for i, (a, b) in enumerate(zip(chain, chain[1:]), 1)),
    RagRecruitment(completed=extra[-1], ligase=ligase, marked=marked, gap=gator1, bound=bound),
)
# Chain index counts Ub. Every state holds one GDP-RagA and all
# except marked and bound hold one RNF152. Only bound retains GATOR1.
start: dict[Stock, Quantity] = {s: 0 * U for s in (*extra, marked, bound)}
