"""Move packaged distal arms into a growing motile cilium.

Compare DNAAF19 register use with and without competing ARL3 cargo.
Supply the prepacked cohort instead of preloading delivered arms. Count
one arm across cytosolic, intraflagellar, delivered and installed states.
Each spent complex retains DNAAF9 and one GTP-bound ARL3 until recycling
beyond this pulse. ATP demand of installed motors remains in l12_spokes.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, parameter, reads_amount, spend
from runs.contributions.l01_pde6d import switch
from runs.contributions.l08_dynein2 import cilium
from runs.contributions.l12_dnaaf19 import delivered
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class DistalTransport(Component):
    source = (
        "R-HSA-9993604, doi:10.1038/s41594-025-01680-9. Human airway "
        "DNAAF9 interacts with outer arm subunits, IFT and ARL3. Apply "
        "the nonhuman Shulin displacement mechanism as a hypothesis. "
        "Assume one chaperone per distal arm, 2 T transit with IFT "
        "permissive and 1 T unloading at unit ARL3-GTP as for PDE6D. "
        "Assume final docking follows chaperone release."
    )
    packed: Stock = reads_amount(U)
    arrived: Stock = reads_amount(U)
    arl3: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    available: Stock = reads_amount(U)
    transit = parameter(0.5 / T, nonnegative=True)
    release = parameter(1 / (U * T), nonnegative=True)
    enter = flow(source=packed, target=arrived, rate=transit * packed, publish_total=True)
    unload = cycle(
        rate=release * arrived * arl3,
        per_cycle=[spend(1, arrived), spend(1, arl3), form(1, spent), form(1, available)],
        publish_extent=True,
    )


packed = cell.stock(cytosol, "distal_outer_arm_dnaaf9", U)
arrived = cell.stock(cilium, "distal_outer_arm_dnaaf9", U)
spent = cell.stock(cilium, "arl3_gtp_dnaaf9", U)
route = DistalTransport(packed=packed, arrived=arrived, arl3=switch, spent=spent, available=delivered)
parts: tuple[Component, ...] = (route,)
start: dict[Stock, Quantity] = {packed: 0 * U, arrived: 0 * U, spent: 0 * U}
