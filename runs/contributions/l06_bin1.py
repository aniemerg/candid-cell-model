"""O00499. At matched endomembrane input compare APP access
and downstream secretase occupancy across sorting capacity.
Count one BACE1 across free, sorted and lysosome-delivered forms
before clearance. Bound retains BIN1 until escape or handoff.
The productive sorting state is separated from the substrate
pool. No change in intrinsic enzyme chemistry is assumed.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l09_bace1 import active
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class EndosomalSorting(Component):
    source = (
        "PMID 27179792 supports BIN1 association and BACE1 "
        "lysosomal trafficking. Assume one adaptor unit per sorted "
        "cargo, 1/(U T) recruitment and 2 T escape as in other "
        "endosomal encounters. Use 1 T onward transit before "
        "lysosomal clearance, additional to basal turnover."
    )
    adaptor: Stock = reads_amount(U)
    cargo: Stock = reads_amount(U)
    sorting: Stock = reads_amount(U)
    delivered: Stock = reads_amount(U)
    binding = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    transit = parameter(1 / T, nonnegative=True)
    bind = cycle(rate=binding * cargo * adaptor,
                 per_cycle=[move(1, cargo, sorting), spend(1, adaptor)])
    escape = cycle(rate=release * sorting, per_cycle=[move(1, sorting, cargo), form(1, adaptor)])
    deliver = cycle(rate=transit * sorting,
                    per_cycle=[move(1, sorting, delivered), form(1, adaptor)], publish_extent=True)


free, held, delivered = states = tuple(cell.stock(cytosol, name, U) for name in (
    "endosomal_bin1", "bin1_sorted_bace1", "lysosomal_bace1",
))
parts: tuple[Component, ...] = (
    EndosomalSorting(adaptor=free, cargo=active, sorting=held, delivered=delivered).named("bin1_endosomalsorting"),
    Access(pool=free).named("endosomal_bin1_access"),
    Access(pool=active).named("mature_bace1_access"),
    synthesis(free, 0 * U / T, source="Optional sorting-competent BIN1 input."),
    degradation(free, 0.1 / T, source="Borrow free BACE1 lifetime 10 T."),
    degradation(delivered, 0.5 / T, source="Illustrative 2 T post-delivery lifetime."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
