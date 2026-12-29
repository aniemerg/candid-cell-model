"""At equal total 4E-BP2 compare unmodified and doubly modified pulses.
Follow eIF4G licensing and committed MAP1B starts. Include both
inhibitor-bound states in cap totals and each in its own factor balance.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l05_cap import cap
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class CapExclusion(Component):
    source = (
        "Q13542 PMID 30765518 supports translational repression. PMID "
        "25533957 reports about 100-fold weaker eIF4E affinity after "
        "dual Thr37/46 phosphorylation. Borrow this ratio only, modeling "
        "lower accessible fraction as slower association with unchanged "
        "release. Assume each bound form excludes eIF4G from one MAP1B "
        "cap. Borrow l05_cap 2/(U T) binding and 0.5/T release. Hold "
        "phosphorylation states fixed over this short competition pulse."
    )
    cap: Stock = reads_amount(U)
    plain: Stock = reads_amount(U)
    modified: Stock = reads_amount(U)
    strong: Stock = reads_amount(U)
    weak: Stock = reads_amount(U)
    binding = parameter(2 / (U * T), nonnegative=True)
    accessibility = parameter(0.01, within=(0, 1))
    release = parameter(0.5 / T, nonnegative=True)
    capture = cycle(rate=binding * cap * plain,
                    per_cycle=[move(1, cap, strong), spend(1, plain)])
    detach = cycle(rate=release * strong, per_cycle=[move(1, strong, cap), form(1, plain)])
    residual = cycle(rate=accessibility * binding * cap * modified,
                     per_cycle=[move(1, cap, weak), spend(1, modified)])
    recover = cycle(rate=release * weak, per_cycle=[move(1, weak, cap), form(1, modified)])


plain, modified, strong, weak = (
    cell.stock(cytosol, name, U) for name in (
        "free_eif4ebp2", "diphospho_eif4ebp2", "map1b_eif4e_4ebp2", "map1b_eif4e_diphospho_4ebp2",
    )
)
binding = CapExclusion(cap=cap, plain=plain, modified=modified, strong=strong, weak=weak)
parts: tuple[Component, ...] = (binding,)
start: dict[Stock, Quantity] = {s: 0 * U for s in (plain, modified, strong, weak)}
