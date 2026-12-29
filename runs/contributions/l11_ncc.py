"""Optional apical NCC in the same sodium and chloride reservoirs.

Treat both sides as equal reference volumes, ignoring activity coefficients.
The two opposing gross requests give inward net movement when the external
Na-Cl product is larger, before other consumers restrict access. Each granted
cycle moves both ions together. The Na/K pump sees the cytosolic Na change.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l06_slc6a14 import chloride_in, chloride_out
from runs.contributions.l10_nak import sodium_in, sodium_out
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class SodiumChlorideTransport(Component):
    source = (
        "P55017 310132 (IDA, Na-Cl), PMID 36792826 human NCC structures "
        "and functional assays, PMC3350128 electroneutral 1:1 stoichiometry. "
        "Omit potassium despite the broader IBA annotation 898639. "
        "Assume unsaturated reversible transport. At 3 U of each outside "
        "ion and 1 U active NCC request 0.45 U/T, 15% of each outside "
        "turnover ceiling. Activity absorbs upstream phosphorylation."
    )
    carrier: Stock = reads_amount(U)
    na_i: Stock = reads_amount(U)
    na_o: Stock = reads_amount(U)
    cl_i: Stock = reads_amount(U)
    cl_o: Stock = reads_amount(U)
    transport = parameter(0.05 / (U * U * T), nonnegative=True)
    inward = cycle(
        rate=transport * carrier * na_o * cl_o,
        per_cycle=[move(1, na_o, na_i), move(1, cl_o, cl_i)], publish_extent=True,
    )
    outward = cycle(
        rate=transport * carrier * na_i * cl_i,
        per_cycle=[move(1, na_i, na_o), move(1, cl_i, cl_o)], publish_extent=True,
    )


active = cell.stock(cytosol, "active_apical_slc12a3", U)
exchange = SodiumChlorideTransport(
    carrier=active, na_i=sodium_in, na_o=sodium_out, cl_i=chloride_in, cl_o=chloride_out,
)
supply = synthesis(active, 0 * U / T, source="Pulse only unless sustained epithelial supply is specified.")
loss = degradation(active, 0.05 / T, source="Assume 20 T surface lifetime as in SMCT1.")
parts: tuple[Component, ...] = (exchange, supply, loss)
start: dict[Stock, Quantity] = {active: 0 * U}
