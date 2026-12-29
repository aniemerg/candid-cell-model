"""Respiratory cilia RS1 and RS2. Q5TD94 and PMID 34871179,
twofold symmetric mouse radial spoke head. Represent one full
complement of each subunit type per head, leaving human copy numbers
open. Compare ARMC2 loading at fixed NME5 and varying RSPH4A.
Count one set of each in the shared body and every subsequent spoke
state. Supply incomplete precursors in place of l01_nme5 inputs.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount, spend
from runs.contributions.l01_nme5 import SpokeNeckAssembly, first, other
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class SpokeHeadBody(Component):
    source = (
        "PMID 34871179, compact Rsph4a/Rsph9 body. Assume cytosolic "
        "assembly before joining RSPH1-bearing precursors and stable "
        "incorporation. Borrow 1 T at unit amounts from neck assembly."
    )
    four: Stock = reads_amount(U)
    nine: Stock = reads_amount(U)
    body: Stock = reads_amount(U)
    association = parameter(1 / (U * T), nonnegative=True)
    build = cycle(rate=association * four * nine,
                  per_cycle=[move(1, four, body), spend(1, nine)], publish_extent=True)


class SpokeHeadLoading(SpokeNeckAssembly):
    source = (
        "Assume equivalent RS1 and RS2 body demand before NME5 loading. "
        "Borrow its 1 T unit-stock capture and 2/T allocation ceiling."
    )


four, nine, body, rs1, rs2 = (
    cell.stock(cytosol, name, U) for name in (
        "rsph4a_sets", "rsph9_sets", "rsph4a_rsph9_body", "rs1_before_body_nme5", "rs2_before_body_nme5",
    )
)
parts: tuple[Component, ...] = (
    SpokeHeadBody(four=four, nine=nine, body=body),
    SpokeHeadLoading(available=body, first=rs1, second=rs2, one=first, two=other),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (four, nine, body, rs1, rs2)}
