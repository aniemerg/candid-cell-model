"""P50336 RHEA:25576 PMID 21048046. Count FAD-loaded PPOX sites
on the intermembrane face of the inner membrane. Assume mitochondrial
oxygen mixes rapidly across this membrane, competing with complex IV.
Resolve transfer of the oxidized ring to matrix-facing FECH without
assigning a specific transporter. No free iron used until FECH.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, parameter, reads_amount, spend
from runs.contributions.l03_fech import ring
from runs.contributions.l03_tmlhe import oxygen
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class RingOxidation(Component):
    source = (
        "P50336. Pool sequential oxygen reductions at one effective "
        "1 U oxygen midpoint. Borrow FECH maximal 1/T turnover and "
        "1 U ring midpoint. Assume 1 T transfer. Peroxide counts "
        "production equivalents before buffering."
    )
    enzyme: Stock = reads_amount(U)
    precursor: Stock = reads_amount(U)
    oxygen: Stock = reads_amount(U)
    peroxide: Stock = reads_amount(U)
    exposed: Stock = reads_amount(U)
    available: Stock = reads_amount(U)
    turnover = parameter(1 / T, nonnegative=True)
    transit = parameter(1 / T, nonnegative=True)
    oxidize = cycle(
        rate=turnover * enzyme * precursor / (1 * U + precursor) * oxygen / (1 * U + oxygen),
        per_cycle=[spend(1, precursor), spend(3, oxygen), form(1, exposed), form(3, peroxide)],
        publish_extent=True,
    )
    transfer = flow(source=exposed, target=available, rate=transit * exposed, publish_total=True)


active, precursor, exposed, peroxide = (
    cell.stock(matrix, name, U) for name in (
        "ims_active_ppox", "ims_protoporphyrinogen_ix", "ims_protoporphyrin_ix",
        "ims_ppox_peroxide_equivalents",
    )
)
route = RingOxidation(enzyme=active, precursor=precursor, oxygen=oxygen,
                      peroxide=peroxide, exposed=exposed, available=ring)
parts: tuple[Component, ...] = (
    route, synthesis(active, 0.05 * U / T, source="Assume unit active site delivery balance."),
    degradation(active, 0.05 / T, source="Borrow FECH mean lifetime of 20 T."),
)
# At fixed iron vary PPOX. Each ring delivered plus each exposed ring
# remaining costs three oxygen, even when FECH is iron limited.
start: dict[Stock, Quantity] = {active: 1 * U, precursor: 0 * U, exposed: 0 * U, peroxide: 0 * U}
