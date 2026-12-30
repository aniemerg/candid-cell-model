"""Human GLYATL2 (Q8WU03), ER-associated acyl transfer using cytosol-accessible glycine and a long-chain acyl donor.

Use a single limited site population with alternative substrate weights.
Hydrogen ions and water are buffered. Neglect product inhibition.
Assume one effective active site per competent chain, rapid substrate
occupancy and independent saturation by shared secondary substrates.
Use the HPA hepatocyte RNA scale and elongation approximation in
runs.processing_clients with UniProtKB length 294.
Initial mRNA equivalent 0 nCPM. A zero means conditional supply.
All turnover, loss and assembly rates are assumed.
PMID 20305126. Assume 10 micromolar per U locally for listed apparent Km values.
RHEA:51272 oleoyl_coa to n_oleoylglycine. Km 4.4 micromolar.
"""

from cellmodel import Component, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.processing_clients import translated_product
from runs.protein_turnover import degradation
from runs.contributions.l01_naa80 import coa as pool_coa
from runs.contributions.l05_shmt1 import glycine as pool_glycine
from runs.contributions.l06_glyatl3 import amide as pool_n_oleoylglycine
from runs.contributions.l06_scd5 import oleoyl as pool_oleoyl_coa


class ActiveSite(Component):
    source = __doc__
    enzyme: Stock = reads_amount(U)
    coa: Stock = reads_amount(U)
    glycine: Stock = reads_amount(U)
    n_oleoylglycine: Stock = reads_amount(U)
    oleoyl_coa: Stock = reads_amount(U)
    turnover = parameter(1 / T, nonnegative=True)
    secondary_half = parameter(1 * U, within=(0.0001, 1000))
    half_51272 = parameter(0.44 * U, within=(0.0001, 1000))
    _weight_51272 = oleoyl_coa / half_51272
    _capacity = (
        turnover * enzyme / (
            1
            + _weight_51272
        )
        * glycine / (secondary_half + glycine)
    )
    conversion_51272 = cycle(
        rate=_capacity * _weight_51272,
        per_cycle=[
            spend(1, oleoyl_coa),
            spend(1, glycine),
            form(1, n_oleoylglycine),
            form(1, coa),
        ],
        publish_extent=True,
    )


active = cell.stock(cytosol, "active_glyatl2", U)
loss = 0.05 / T
entry, decay, translation, initial = translated_product(
    "glyatl2_", 0 * U / 1_000_000, True, (400 / 294) / T, active,
)
parts = (
    entry, decay, translation,
    degradation(active, loss, source=__doc__),
    ActiveSite(
        enzyme=active,
        coa=pool_coa,
        glycine=pool_glycine,
        n_oleoylglycine=pool_n_oleoylglycine,
        oleoyl_coa=pool_oleoyl_coa,
    ).named("bl_glyatl2_activity"),
)
start = {**initial, active: 0 * U}
