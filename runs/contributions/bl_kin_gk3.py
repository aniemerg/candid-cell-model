"""Human GK3 (Q14409), ATP-dependent phosphorylation using cytosol-accessible metabolites.

Use a single limited site population with alternative substrate weights.
Hydrogen ions and water are buffered. Neglect product inhibition.
Assume one effective active site per competent chain, rapid substrate
occupancy and independent saturation by shared secondary substrates.
Use the HPA hepatocyte RNA scale and elongation approximation in
runs.processing_clients with UniProtKB length 553.
Initial mRNA equivalent 0 nCPM. A zero means conditional supply.
All turnover, loss and assembly rates are assumed.
Conditional mitochondrial outer surface activity in germ cells only.
RHEA:21644 glycerol to glycerol_3_phosphate. Midpoint assumed.
"""

from cellmodel import Component, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.processing_clients import translated_product
from runs.protein_turnover import degradation
from runs.contributions.l10_exchange import adp_c as pool_adp
from runs.contributions.l10_exchange import atp_c as pool_atp
from runs.contributions.l01_lipe import glycerol as pool_glycerol
from runs.contributions.l01_gpcpd1 import glycerol3p as pool_glycerol_3_phosphate


class ActiveSite(Component):
    source = __doc__
    enzyme: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    glycerol: Stock = reads_amount(U)
    glycerol_3_phosphate: Stock = reads_amount(U)
    turnover = parameter(0.5 / T, nonnegative=True)
    secondary_half = parameter(1 * U, within=(0.0001, 1000))
    half_21644 = parameter(1 * U, within=(0.0001, 1000))
    _weight_21644 = glycerol / half_21644
    _capacity = (
        turnover * enzyme / (
            1
            + _weight_21644
        )
        * atp / (secondary_half + atp)
    )
    conversion_21644 = cycle(
        rate=_capacity * _weight_21644,
        per_cycle=[
            spend(1, glycerol),
            spend(1, atp),
            form(1, glycerol_3_phosphate),
            form(1, adp),
        ],
        publish_extent=True,
    )


active = cell.stock(cytosol, "active_gk3", U)
loss = 0.05 / T
entry, decay, translation, initial = translated_product(
    "gk3_", 0 * U / 1_000_000, True, (400 / 553) / T, active,
)
parts = (
    entry, decay, translation,
    degradation(active, loss, source=__doc__),
    ActiveSite(
        enzyme=active,
        adp=pool_adp,
        atp=pool_atp,
        glycerol=pool_glycerol,
        glycerol_3_phosphate=pool_glycerol_3_phosphate,
    ).named("bl_gk3_activity"),
)
start = {**initial, active: 0 * U}
