"""NUP85 can hold SEH1L even when the Y arm cannot be completed.

Q9BW27. Human analytical gel filtration (PMID 26391640) showed NUP43
recruitment by NUP85:SEH1L. Resolve this step downstream of l08_seh1l
and upstream of l08_sec13. Compare increasing NUP85 at low versus high
NUP43, tracking GATOR2 assembly and TNPO1-accessible Y production.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount, spend
from runs.contributions.l08_sec13 import y_set
from runs.contributions.l08_seh1l import pair
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class YArmCompletion(Component):
    source = (
        "Assume stable 1:1:1 trimer and one set of remaining partners "
        "excluding SEC13. Order beyond trimer formation is illustrative. "
        "Match the unit-input 1 T SEH1L capture time at both steps."
    )
    pair: Stock = reads_amount(U)
    nup43: Stock = reads_amount(U)
    arm: Stock = reads_amount(U)
    rest: Stock = reads_amount(U)
    prepared: Stock = reads_amount(U)
    capture = parameter(1 / (U * T), nonnegative=True)
    joining = parameter(1 / (U * T), nonnegative=True)
    recruit = cycle(rate=capture * pair * nup43,
                    per_cycle=[move(1, pair, arm), spend(1, nup43)])
    attach = cycle(rate=joining * arm * rest,
                   per_cycle=[move(1, arm, prepared), spend(1, rest)], publish_extent=True)


nup43 = cell.stock(cytosol, "free_nup43", U)
arm = cell.stock(cytosol, "nup85_seh1l_nup43", U)
rest = cell.stock(cytosol, "y_remainder_without_arm_sec13", U)
route = YArmCompletion(pair=pair, nup43=nup43, arm=arm, rest=rest, prepared=y_set)
parts: tuple[Component, ...] = (route,)
# Count one NUP85 in the pair, arm and each completed attachment.
start: dict[Stock, Quantity] = {nup43: 0 * U, arm: 0 * U, rest: 0 * U}
