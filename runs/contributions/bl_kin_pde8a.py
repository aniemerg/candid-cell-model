"""Human PDE8A (O60658), cytoplasm-accessible cyclic nucleotide hydrolysis.

Use a single limited site population with alternative substrate weights.
Hydrogen ions and water are buffered. Neglect product inhibition.
Assume one effective active site per competent chain, rapid substrate
occupancy and independent saturation by shared secondary substrates.
Use the HPA hepatocyte RNA scale and elongation approximation in
runs.processing_clients with UniProtKB length 829.
Initial mRNA equivalent 108.5 nCPM. A zero means conditional supply.
All turnover, loss and assembly rates are assumed.
RHEA:25277 camp to amp. Midpoint assumed.
"""

from cellmodel import Component, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.processing_clients import translated_product
from runs.protein_turnover import degradation
from runs.contributions.l05_dtd1 import amp as pool_amp
from runs.contributions.l06_adrb1 import camp as pool_camp


class ActiveSite(Component):
    source = __doc__
    enzyme: Stock = reads_amount(U)
    amp: Stock = reads_amount(U)
    camp: Stock = reads_amount(U)
    turnover = parameter(1 / T, nonnegative=True)
    half_25277 = parameter(1 * U, within=(0.0001, 1000))
    _weight_25277 = camp / half_25277
    _capacity = (
        turnover * enzyme / (
            1
            + _weight_25277
        )
    )
    conversion_25277 = cycle(
        rate=_capacity * _weight_25277,
        per_cycle=[
            spend(1, camp),
            form(1, amp),
        ],
        publish_extent=True,
    )


active = cell.stock(cytosol, "active_pde8a", U)
loss = 0.05 / T
entry, decay, translation, initial = translated_product(
    "pde8a_", 108.5 * U / 1_000_000, True, (400 / 829) / T, active,
)
parts = (
    entry, decay, translation,
    degradation(active, loss, source=__doc__),
    ActiveSite(
        enzyme=active,
        amp=pool_amp,
        camp=pool_camp,
    ).named("bl_pde8a_activity"),
)
start = {**initial, active: 0 * U}
