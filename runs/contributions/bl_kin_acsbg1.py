"""Human ACSBG1 (Q96GR2), cytosol-facing fatty acid activation only. ATP supplies AMP and diphosphate. Ignore direct solute transport.

Use a single limited site population with alternative substrate weights.
Hydrogen ions and water are buffered. Neglect product inhibition.
Assume one effective active site per competent chain, rapid substrate
occupancy and independent saturation by shared secondary substrates.
Use the HPA hepatocyte RNA scale and elongation approximation in
runs.processing_clients with UniProtKB length 724.
Initial mRNA equivalent 0.3 nCPM. A zero means conditional supply.
All turnover, loss and assembly rates are assumed.
RHEA:33619 free_myristate to myristoyl_coa. Midpoint assumed.
RHEA:30751 palmitate to palmitoyl_coa. Midpoint assumed.
RHEA:33615 stearate to stearoyl_coa. Midpoint assumed.
RHEA:46208 eicosanoate to eicosanoyl_coa. Midpoint assumed.
RHEA:33607 oleate to oleoyl_coa. Midpoint assumed.
RHEA:33651 linoleate to linoleoyl_coa. Midpoint assumed.
RHEA:33647 palmitoleate to palmitoleoyl_coa. Midpoint assumed.
"""

from cellmodel import Component, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.processing_clients import translated_product
from runs.protein_turnover import degradation
from runs.contributions.l05_dtd1 import amp as pool_amp
from runs.contributions.l10_exchange import atp_c as pool_atp
from runs.contributions.l01_naa80 import coa as pool_coa
from runs.contributions.l05_eicosanoate import acid as pool_eicosanoate
from runs.contributions.l05_c20_er import c20 as pool_eicosanoyl_coa
from runs.contributions.l10_abhd3 import myristate as pool_free_myristate
from runs.contributions.l03_linoleate_cpt import acid as pool_linoleate
from runs.contributions.l03_linoleate_cpt import acyl as pool_linoleoyl_coa
from runs.contributions.l06_lamtor1 import c14 as pool_myristoyl_coa
from runs.contributions.l01_lipe import oleate as pool_oleate
from runs.contributions.l06_scd5 import oleoyl as pool_oleoyl_coa
from runs.contributions.l05_pnpla2 import palmitate as pool_palmitate
from runs.contributions.l03_palmitoleate_return import acid as pool_palmitoleate
from runs.contributions.l03_porcn import donor as pool_palmitoleoyl_coa
from runs.contributions.l03_bbox1 import acyl_c as pool_palmitoyl_coa
from runs.contributions.l05_dtd1 import ppi as pool_pyrophosphate
from runs.contributions.l05_stearate import acid as pool_stearate
from runs.contributions.l06_scd5 import stearoyl as pool_stearoyl_coa


class ActiveSite(Component):
    source = __doc__
    enzyme: Stock = reads_amount(U)
    amp: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    coa: Stock = reads_amount(U)
    eicosanoate: Stock = reads_amount(U)
    eicosanoyl_coa: Stock = reads_amount(U)
    free_myristate: Stock = reads_amount(U)
    linoleate: Stock = reads_amount(U)
    linoleoyl_coa: Stock = reads_amount(U)
    myristoyl_coa: Stock = reads_amount(U)
    oleate: Stock = reads_amount(U)
    oleoyl_coa: Stock = reads_amount(U)
    palmitate: Stock = reads_amount(U)
    palmitoleate: Stock = reads_amount(U)
    palmitoleoyl_coa: Stock = reads_amount(U)
    palmitoyl_coa: Stock = reads_amount(U)
    pyrophosphate: Stock = reads_amount(U)
    stearate: Stock = reads_amount(U)
    stearoyl_coa: Stock = reads_amount(U)
    turnover = parameter(1 / T, nonnegative=True)
    secondary_half = parameter(1 * U, within=(0.0001, 1000))
    half_33619 = parameter(2 * U, within=(0.0001, 1000))
    relative_33619 = parameter(0.4 * U / U, nonnegative=True)
    _weight_33619 = free_myristate / half_33619
    half_30751 = parameter(0.5 * U, within=(0.0001, 1000))
    _weight_30751 = palmitate / half_30751
    half_33615 = parameter(1 * U, within=(0.0001, 1000))
    relative_33615 = parameter(0.8 * U / U, nonnegative=True)
    _weight_33615 = stearate / half_33615
    half_46208 = parameter(1 * U, within=(0.0001, 1000))
    relative_46208 = parameter(0.7 * U / U, nonnegative=True)
    _weight_46208 = eicosanoate / half_46208
    half_33607 = parameter(1 * U, within=(0.0001, 1000))
    relative_33607 = parameter(0.7 * U / U, nonnegative=True)
    _weight_33607 = oleate / half_33607
    half_33651 = parameter(2 * U, within=(0.0001, 1000))
    relative_33651 = parameter(0.5 * U / U, nonnegative=True)
    _weight_33651 = linoleate / half_33651
    half_33647 = parameter(1 * U, within=(0.0001, 1000))
    relative_33647 = parameter(0.6 * U / U, nonnegative=True)
    _weight_33647 = palmitoleate / half_33647
    _capacity = (
        turnover * enzyme / (
            1
            + _weight_33619
            + _weight_30751
            + _weight_33615
            + _weight_46208
            + _weight_33607
            + _weight_33651
            + _weight_33647
        )
        * atp / (secondary_half + atp)
        * coa / (secondary_half + coa)
    )
    conversion_33619 = cycle(
        rate=_capacity * _weight_33619 * relative_33619,
        per_cycle=[
            spend(1, free_myristate),
            spend(1, atp),
            spend(1, coa),
            form(1, myristoyl_coa),
            form(1, amp),
            form(1, pyrophosphate),
        ],
        publish_extent=True,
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
    conversion_33615 = cycle(
        rate=_capacity * _weight_33615 * relative_33615,
        per_cycle=[
            spend(1, stearate),
            spend(1, atp),
            spend(1, coa),
            form(1, stearoyl_coa),
            form(1, amp),
            form(1, pyrophosphate),
        ],
        publish_extent=True,
    )
    conversion_46208 = cycle(
        rate=_capacity * _weight_46208 * relative_46208,
        per_cycle=[
            spend(1, eicosanoate),
            spend(1, atp),
            spend(1, coa),
            form(1, eicosanoyl_coa),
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
    conversion_33647 = cycle(
        rate=_capacity * _weight_33647 * relative_33647,
        per_cycle=[
            spend(1, palmitoleate),
            spend(1, atp),
            spend(1, coa),
            form(1, palmitoleoyl_coa),
            form(1, amp),
            form(1, pyrophosphate),
        ],
        publish_extent=True,
    )


active = cell.stock(cytosol, "active_acsbg1", U)
loss = 0.05 / T
entry, decay, translation, initial = translated_product(
    "acsbg1_", 0.3 * U / 1_000_000, True, (400 / 724) / T, active,
)
parts = (
    entry, decay, translation,
    degradation(active, loss, source=__doc__),
    ActiveSite(
        enzyme=active,
        amp=pool_amp,
        atp=pool_atp,
        coa=pool_coa,
        eicosanoate=pool_eicosanoate,
        eicosanoyl_coa=pool_eicosanoyl_coa,
        free_myristate=pool_free_myristate,
        linoleate=pool_linoleate,
        linoleoyl_coa=pool_linoleoyl_coa,
        myristoyl_coa=pool_myristoyl_coa,
        oleate=pool_oleate,
        oleoyl_coa=pool_oleoyl_coa,
        palmitate=pool_palmitate,
        palmitoleate=pool_palmitoleate,
        palmitoleoyl_coa=pool_palmitoleoyl_coa,
        palmitoyl_coa=pool_palmitoyl_coa,
        pyrophosphate=pool_pyrophosphate,
        stearate=pool_stearate,
        stearoyl_coa=pool_stearoyl_coa,
    ).named("bl_acsbg1_activity"),
)
start = {**initial, active: 0 * U}
