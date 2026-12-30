"""Human SGPP2 (Q8IWX5), ER phosphatase with fast leaflet exchange and cytosol-equivalent amounts.

Use a single limited site population with alternative substrate weights.
Hydrogen ions and water are buffered. Neglect product inhibition.
Assume one effective active site per competent chain, rapid substrate
occupancy and independent saturation by shared secondary substrates.
Use the HPA hepatocyte RNA scale and elongation approximation in
runs.processing_clients with UniProtKB length 399.
Initial mRNA equivalent 0.1 nCPM. A zero means conditional supply.
All turnover, loss and assembly rates are assumed.
RHEA:27514 sphinganine_1_phosphate to sphinganine. Midpoint assumed.
RHEA:27518 sphingosine_1_phosphate to sphingosine. Midpoint assumed.
"""

from cellmodel import Component, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.processing_clients import translated_product
from runs.protein_turnover import degradation
from runs.contributions.l10_nak import phosphate_c as pool_phosphate
from runs.contributions.l06_sphk2 import sphinganine as pool_sphinganine
from runs.contributions.l12_sgpl1 import substrate as pool_sphinganine_1_phosphate
from runs.contributions.l09_sphingosine import lipid as pool_sphingosine
from runs.contributions.l09_sphingosine import s1p as pool_sphingosine_1_phosphate


class ActiveSite(Component):
    source = __doc__
    enzyme: Stock = reads_amount(U)
    phosphate: Stock = reads_amount(U)
    sphinganine: Stock = reads_amount(U)
    sphinganine_1_phosphate: Stock = reads_amount(U)
    sphingosine: Stock = reads_amount(U)
    sphingosine_1_phosphate: Stock = reads_amount(U)
    turnover = parameter(1 / T, nonnegative=True)
    half_27514 = parameter(1 * U, within=(0.0001, 1000))
    _weight_27514 = sphinganine_1_phosphate / half_27514
    half_27518 = parameter(1 * U, within=(0.0001, 1000))
    _weight_27518 = sphingosine_1_phosphate / half_27518
    _capacity = (
        turnover * enzyme / (
            1
            + _weight_27514
            + _weight_27518
        )
    )
    conversion_27514 = cycle(
        rate=_capacity * _weight_27514,
        per_cycle=[
            spend(1, sphinganine_1_phosphate),
            form(1, sphinganine),
            form(1, phosphate),
        ],
        publish_extent=True,
    )
    conversion_27518 = cycle(
        rate=_capacity * _weight_27518,
        per_cycle=[
            spend(1, sphingosine_1_phosphate),
            form(1, sphingosine),
            form(1, phosphate),
        ],
        publish_extent=True,
    )


active = cell.stock(cytosol, "active_sgpp2", U)
loss = 0.05 / T
entry, decay, translation, initial = translated_product(
    "sgpp2_", 0.1 * U / 1_000_000, True, (400 / 399) / T, active,
)
parts = (
    entry, decay, translation,
    degradation(active, loss, source=__doc__),
    ActiveSite(
        enzyme=active,
        phosphate=pool_phosphate,
        sphinganine=pool_sphinganine,
        sphinganine_1_phosphate=pool_sphinganine_1_phosphate,
        sphingosine=pool_sphingosine,
        sphingosine_1_phosphate=pool_sphingosine_1_phosphate,
    ).named("bl_sgpp2_activity"),
)
start = {**initial, active: 0 * U}
