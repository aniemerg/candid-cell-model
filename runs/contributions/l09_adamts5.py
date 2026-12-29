"""R-HSA-1592310. Select ADAMTS5 among extracellular alternatives
(Gendron et al. 2007, comparison with ADAMTS4). Resolve the
interglobular cleavage only. Ignore preferential CS2 cuts. G1 binds
HA and link protein (PMID 7752148). Keep the footprint occupied
during this pulse. Removing the G3-bearing fragment deprives the
TNC and fibulin branches of intact aggregate. Use the matrix
boundary convention of l02_acan.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l02_acan import retained
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class MatrixAggrecanase(Component):
    source = (
        "Assume 0.1/T at unit active enzyme to compare with HAPLN1 "
        "loss. Assume Zn and water available. Count one G1 fragment "
        "on ten HA repeats and one HAPLN1, and one soluble remainder "
        "per original core. Count either fragment series for core balance."
    )
    enzyme: Stock = reads_amount(U)
    aggregate: Stock = reads_amount(U)
    residual: Stock = reads_amount(U)
    released: Stock = reads_amount(U)
    activity = parameter(0.1 / (U * T), nonnegative=True)
    cleave = cycle(rate=activity * enzyme * aggregate,
                   per_cycle=[spend(1, aggregate), form(1, residual), form(1, released)],
                   publish_extent=True)


active = cell.stock(cytosol, "matrix_active_adamts5", U)
residual = cell.stock(cytosol, "matrix_acan_g1_ha_hapln1", U)
released = cell.stock(cytosol, "matrix_acan_igd_c_terminal_fragment", U)
parts: tuple[Component, ...] = (
    MatrixAggrecanase(enzyme=active, aggregate=retained, residual=residual, released=released),
    synthesis(active, 0 * U / T, source="Optional pulse of secreted mature ADAMTS5."),
    degradation(active, 0.1 / T, source="Assume mean matrix lifetime 10 T as for link retention."),
)
start: dict[Stock, Quantity] = {active: 0 * U, residual: 0 * U, released: 0 * U}
