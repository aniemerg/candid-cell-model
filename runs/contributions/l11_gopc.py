"""Partition mature endosomal CFTR between K18 return and CAL sorting.

Compare chloride exchange and VAMP4 reuse at fixed STX6 and variable
GOPC. Follow both channel forms to lysosome-directed cargo before
degradation. Retain the LMTK2 mark throughout that branch.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l01_ska2 import SkaPairing
from runs.contributions.l09_turnover import Access
from runs.contributions.l11_lmtk2 import inside, marked_inside
from runs.contributions.l11_stx6 import six
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class CalBinding(SkaPairing):
    source = (
        "Q9HD26 PMID 11707463 CFTR-CAL association. PMC2847522 "
        "CAL-STX6-dependent lysosomal sorting. Assume one PDZ site "
        "per channel and one STX6 per captured complex. Borrow K18 "
        "1 T encounter at unit stocks and assume 2 T escape."
    )


class CalSorting(Component):
    source = (
        "Select a post-endocytic mature CFTR cohort. Assume both "
        "LMTK2 states retain PDZ access and 1 T sorting after STX6 "
        "capture. Return STX6 and CAL without assigning STX6 as a "
        "lysosomal fusogen. Further processing unresolved."
    )
    occupied: Stock = reads_amount(U)
    channel: Stock = reads_amount(U)
    adaptor: Stock = reads_amount(U)
    syntaxin: Stock = reads_amount(U)
    transit = parameter(1 / T, nonnegative=True)
    commit = cycle(rate=transit * occupied,
                   per_cycle=[move(1, occupied, channel), form(1, adaptor), form(1, syntaxin)],
                   publish_extent=True)


free = cell.stock(cytosol, "available_gopc", U)
routes = tuple((name, cargo, *(cell.stock(cytosol, prefix + name, U)
               for prefix in ("gopc_", "stx6_gopc_", "lysosome_directed_")))
               for name, cargo in (("cftr", inside), ("cftr_lmtk2", marked_inside)))
parts: tuple[Component, ...] = (
    Access(pool=free).named("gopc_cargo_access"),
    Access(pool=six).named("stx6_cal_or_snares"),
    *(part for name, cargo, bound, ternary, sorted_pool in routes for part in (
        Access(pool=cargo).named("gopc_or_k18_" + name),
        Access(pool=bound).named("cal_release_or_stx6_" + name),
        Access(pool=ternary).named("cal_release_or_sort_" + name),
        CalBinding(first=free, second=cargo, pair=bound).named("cal_capture_" + name),
        CalBinding(first=bound, second=six, pair=ternary).named("cal_stx6_" + name),
        CalSorting(occupied=ternary, channel=sorted_pool, adaptor=free, syntaxin=six).named("cal_sort_" + name),
    )),
)
start: dict[Stock, Quantity] = {free: 0 * U, **{s: 0 * U for row in routes for s in row[2:]}}
