"""Human SLC27A3 (Q5K4L6), cytosol-facing fatty acid activation only. ATP supplies AMP and diphosphate. Ignore direct solute transport.

Use a single limited site population with alternative substrate weights.
Hydrogen ions and water are buffered. Neglect product inhibition.
Assume one effective active site per competent chain, rapid substrate
occupancy and independent saturation by shared secondary substrates.
Use the HPA hepatocyte RNA scale and elongation approximation in
runs.processing_clients with UniProtKB length 683.
Initial mRNA equivalent 4.5 nCPM. A zero means conditional supply.
All turnover, loss and assembly rates are assumed.
RHEA:30751 palmitate to palmitoyl_coa. Midpoint assumed.
RHEA:33607 oleate to oleoyl_coa. Midpoint assumed.
RHEA:33651 linoleate to linoleoyl_coa. Midpoint assumed.
"""

from cellmodel import Component, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.processing_clients import translated_product
from runs.protein_turnover import degradation
from runs.contributions.l05_dtd1 import amp as pool_amp
from runs.contributions.l10_exchange import atp_c as pool_atp
from runs.contributions.l01_naa80 import coa as pool_coa
from runs.contributions.l03_linoleate_cpt import acid as pool_linoleate
from runs.contributions.l03_linoleate_cpt import acyl as pool_linoleoyl_coa
from runs.contributions.l01_lipe import oleate as pool_oleate
from runs.contributions.l06_scd5 import oleoyl as pool_oleoyl_coa
from runs.contributions.l05_pnpla2 import palmitate as pool_palmitate
from runs.contributions.l03_bbox1 import acyl_c as pool_palmitoyl_coa
from runs.contributions.l05_dtd1 import ppi as pool_pyrophosphate


class ActiveSite(Component):
    source = __doc__
    enzyme: Stock = reads_amount(U)
    amp: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    coa: Stock = reads_amount(U)
    linoleate: Stock = reads_amount(U)
    linoleoyl_coa: Stock = reads_amount(U)
    oleate: Stock = reads_amount(U)
    oleoyl_coa: Stock = reads_amount(U)
    palmitate: Stock = reads_amount(U)
    palmitoyl_coa: Stock = reads_amount(U)
    pyrophosphate: Stock = reads_amount(U)
    turnover = parameter(1 / T, nonnegative=True)
    secondary_half = parameter(1 * U, within=(0.0001, 1000))
    half_30751 = parameter(2 * U, within=(0.0001, 1000))
    _weight_30751 = palmitate / half_30751
    half_33607 = parameter(2 * U, within=(0.0001, 1000))
    relative_33607 = parameter(0.5 * U / U, nonnegative=True)
    _weight_33607 = oleate / half_33607
    half_33651 = parameter(4 * U, within=(0.0001, 1000))
    relative_33651 = parameter(0.25 * U / U, nonnegative=True)
    _weight_33651 = linoleate / half_33651
    _capacity = (
        turnover * enzyme / (
            1
            + _weight_30751
            + _weight_33607
            + _weight_33651
        )
        * atp / (secondary_half + atp)
        * coa / (secondary_half + coa)
    )
    conversion_30751 = cycle(
        rate=_capacity * _weight_30751,
        per_cycle=[
            spend(1, palmitate),
            spend(1, atp),
            spend(1, coa),
            form(1, palmitoyl_coa),
            form(1, amp),
            form(1, pyrophosphate),
        ],
        publish_extent=True,
    )
    conversion_33607 = cycle(
        rate=_capacity * _weight_33607 * relative_33607,
        per_cycle=[
            spend(1, oleate),
            spend(1, atp),
            spend(1, coa),
            form(1, oleoyl_coa),
            form(1, amp),
            form(1, pyrophosphate),
        ],
        publish_extent=True,
    )
    conversion_33651 = cycle(
        rate=_capacity * _weight_33651 * relative_33651,
        per_cycle=[
            spend(1, linoleate),
            spend(1, atp),
            spend(1, coa),
            form(1, linoleoyl_coa),
            form(1, amp),
            form(1, pyrophosphate),
        ],
        publish_extent=True,
    )


active = cell.stock(cytosol, "active_slc27a3", U)
loss = 0.05 / T
entry, decay, translation, initial = translated_product(
    "slc27a3_", 4.5 * U / 1_000_000, True, (400 / 683) / T, active,
)
parts = (
    entry, decay, translation,
    degradation(active, loss, source=__doc__),
    ActiveSite(
        enzyme=active,
        amp=pool_amp,
        atp=pool_atp,
        coa=pool_coa,
        linoleate=pool_linoleate,
        linoleoyl_coa=pool_linoleoyl_coa,
        oleate=pool_oleate,
        oleoyl_coa=pool_oleoyl_coa,
        palmitate=pool_palmitate,
        palmitoyl_coa=pool_palmitoyl_coa,
        pyrophosphate=pool_pyrophosphate,
    ).named("bl_slc27a3_activity"),
)
start = {**initial, active: 0 * U}
