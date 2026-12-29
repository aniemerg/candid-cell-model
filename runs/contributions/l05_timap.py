"""Q96T49 PMID 23685145 endothelial TIMAP preferentially associates
with PP1 beta. JBC S0021925820303847 supports competition with
MYPT1 and limited access of myosin light chain to TIMAP-bound PP1.
Resolve one available membrane regulator per released catalytic
subunit. Use l02_mypt1 beta/delta interpretation of the SPI pulse.
Borrow its 1/(U T) encounter and 2 T residence. Compare MYPT1
assembly with fixed SPI release and its single-site RLC reporter
as a proxy only. No extrapolation to endothelial permeability.
Count held PP1 in total released phosphatase across all assemblies."""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l02_integrin_ii import MatrixContact
from runs.contributions.l09_pp1 import released
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class TimapTargeting(MatrixContact):
    source = __doc__


timap = cell.stock(cytosol, "membrane_timap", U)
held = cell.stock(cytosol, "membrane_timap_pp1_beta", U)
parts: tuple[Component, ...] = (
    TimapTargeting(receptor=released, matrix=timap, bound=held),
)
start: dict[Stock, Quantity] = {timap: 0 * U, held: 0 * U}
