"""Q8NG31. R03 CPX-5644, ECO:0005547, O95229(0)|Q8NG31(0).
The zero multiplicity fields leave stoichiometry unresolved.
PMID 27881301 identifies both KNL1C subunits. Assume one each per
assembly equivalent in the l01_knl post-envelope-breakdown pulse.
Only assembled material enters that module's MIS12 capture.
Treat association as stable over the original 4 T window.

For a matched total KNL1 comparison replace the starting preassembled
unit with a unit of KNL1 chain and vary available ZWINT. Compare
dynactin residence, KMN engagement and bypass. Count one of each
subunit in every assembled or engaged complex, including returned
CPX-5644 from bridge disassembly. No concurrent chain synthesis.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount, spend
from runs.contributions.l01_knl import knl
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class OuterPlateAssembly(Component):
    source = __doc__
    chain: Stock = reads_amount(U)
    zwint: Stock = reads_amount(U)
    complexed: Stock = reads_amount(U)
    # Assume association comparable to subsequent docking at 1 U.
    association = parameter(1 / (U * T), nonnegative=True)
    assemble = cycle(rate=association * chain * zwint,
                     per_cycle=[move(1, chain, complexed), spend(1, zwint)], publish_extent=True)


chain = cell.stock(cytosol, "free_mitotic_knl1", U)
zwint = cell.stock(cytosol, "free_mitotic_zwint", U)
parts: tuple[Component, ...] = (
    OuterPlateAssembly(chain=chain, zwint=zwint, complexed=knl),
)
start: dict[Stock, Quantity] = {chain: 0 * U, zwint: 0 * U}
