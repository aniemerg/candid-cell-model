"""Human ETNK2 (Q9NVF9), ATP-dependent phosphorylation using cytosol-accessible metabolites.

Use a single limited site population with alternative substrate weights.
Hydrogen ions and water are buffered. Neglect product inhibition.
Assume one effective active site per competent chain, rapid substrate
occupancy and independent saturation by shared secondary substrates.
Use the HPA hepatocyte RNA scale and elongation approximation in
runs.processing_clients with UniProtKB length 386.
Initial mRNA equivalent 255.5 nCPM. A zero means conditional supply.
All turnover, loss and assembly rates are assumed.
RHEA:13069 ethanolamine to phosphoethanolamine. Midpoint assumed.
"""

from cellmodel import Component, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.processing_clients import translated_product
from runs.protein_turnover import degradation
from runs.contributions.l10_exchange import adp_c as pool_adp
from runs.contributions.l10_exchange import atp_c as pool_atp
from runs.contributions.l06_chkb import ethanolamine as pool_ethanolamine
from runs.contributions.l06_chkb import phosphoethanolamine as pool_phosphoethanolamine


class ActiveSite(Component):
    source = __doc__
    enzyme: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    ethanolamine: Stock = reads_amount(U)
    phosphoethanolamine: Stock = reads_amount(U)
    turnover = parameter(1 / T, nonnegative=True)
    secondary_half = parameter(1 * U, within=(0.0001, 1000))
    half_13069 = parameter(1 * U, within=(0.0001, 1000))
    _weight_13069 = ethanolamine / half_13069
    _capacity = (
        turnover * enzyme / (
            1
            + _weight_13069
        )
        * atp / (secondary_half + atp)
    )
    conversion_13069 = cycle(
        rate=_capacity * _weight_13069,
        per_cycle=[
            spend(1, ethanolamine),
            spend(1, atp),
            form(1, phosphoethanolamine),
            form(1, adp),
        ],
        publish_extent=True,
    )


active = cell.stock(cytosol, "active_etnk2", U)
loss = 0.05 / T
entry, decay, translation, initial = translated_product(
    "etnk2_", 255.5 * U / 1_000_000, True, (400 / 386) / T, active,
)
parts = (
    entry, decay, translation,
    degradation(active, loss, source=__doc__),
    ActiveSite(
        enzyme=active,
        adp=pool_adp,
        atp=pool_atp,
        ethanolamine=pool_ethanolamine,
        phosphoethanolamine=pool_phosphoethanolamine,
    ).named("bl_etnk2_activity"),
)
start = {**initial, active: 0 * U}
