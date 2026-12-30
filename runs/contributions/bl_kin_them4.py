"""Human THEM4 (Q5T1C6), cytosol-accessible fatty acyl thioester hydrolysis.

Use a single limited site population with alternative substrate weights.
Hydrogen ions and water are buffered. Neglect product inhibition.
Assume one effective active site per competent chain, rapid substrate
occupancy and independent saturation by shared secondary substrates.
Use the HPA hepatocyte RNA scale and elongation approximation in
runs.processing_clients with UniProtKB length 240.
Initial mRNA equivalent 31 nCPM. A zero means conditional supply.
All turnover, loss and assembly rates are assumed.
Use the 2-chain form recorded in UniProt. Count active chain equivalents.
PMID 19453107. Assume 10 micromolar per U locally for listed apparent Km values.
RHEA:16645 palmitoyl_coa to palmitate. Km 2.6 micromolar.
RHEA:40119 myristoyl_coa to free_myristate. Km 2.4 micromolar.
RHEA:40139 oleoyl_coa to oleate. Km 5.2 micromolar.
RHEA:40059 decanoyl_coa to decanoate. Midpoint assumed.
RHEA:30143 octanoyl_coa to octanoate. Midpoint assumed.
"""

from cellmodel import Component, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.processing_clients import translated_product
from runs.protein_turnover import degradation
from runs.oligomerization import homomer
from runs.contributions.l01_naa80 import coa as pool_coa
from runs.contributions.l06_acot7_c10 import acid as pool_decanoate
from runs.contributions.l06_decanoyl import chain as pool_decanoyl_coa
from runs.contributions.l10_abhd3 import myristate as pool_free_myristate
from runs.contributions.l06_lamtor1 import c14 as pool_myristoyl_coa
from runs.contributions.l10_octanal import acid as pool_octanoate
from runs.contributions.l02_mboat4 import donor as pool_octanoyl_coa
from runs.contributions.l01_lipe import oleate as pool_oleate
from runs.contributions.l06_scd5 import oleoyl as pool_oleoyl_coa
from runs.contributions.l05_pnpla2 import palmitate as pool_palmitate
from runs.contributions.l03_bbox1 import acyl_c as pool_palmitoyl_coa


class ActiveSite(Component):
    source = __doc__
    enzyme: Stock = reads_amount(U)
    coa: Stock = reads_amount(U)
    decanoate: Stock = reads_amount(U)
    decanoyl_coa: Stock = reads_amount(U)
    free_myristate: Stock = reads_amount(U)
    myristoyl_coa: Stock = reads_amount(U)
    octanoate: Stock = reads_amount(U)
    octanoyl_coa: Stock = reads_amount(U)
    oleate: Stock = reads_amount(U)
    oleoyl_coa: Stock = reads_amount(U)
    palmitate: Stock = reads_amount(U)
    palmitoyl_coa: Stock = reads_amount(U)
    turnover = parameter(1 / T, nonnegative=True)
    half_16645 = parameter(0.26 * U, within=(0.0001, 1000))
    _weight_16645 = palmitoyl_coa / half_16645
    half_40119 = parameter(0.24 * U, within=(0.0001, 1000))
    relative_40119 = parameter(0.6 * U / U, nonnegative=True)
    _weight_40119 = myristoyl_coa / half_40119
    half_40139 = parameter(0.52 * U, within=(0.0001, 1000))
    relative_40139 = parameter(0.8 * U / U, nonnegative=True)
    _weight_40139 = oleoyl_coa / half_40139
    half_40059 = parameter(2 * U, within=(0.0001, 1000))
    relative_40059 = parameter(0.1 * U / U, nonnegative=True)
    _weight_40059 = decanoyl_coa / half_40059
    half_30143 = parameter(4 * U, within=(0.0001, 1000))
    relative_30143 = parameter(0.05 * U / U, nonnegative=True)
    _weight_30143 = octanoyl_coa / half_30143
    _capacity = (
        turnover * enzyme / (
            1
            + _weight_16645
            + _weight_40119
            + _weight_40139
            + _weight_40059
            + _weight_30143
        )
    )
    conversion_16645 = cycle(
        rate=_capacity * _weight_16645,
        per_cycle=[
            spend(1, palmitoyl_coa),
            form(1, palmitate),
            form(1, coa),
        ],
        publish_extent=True,
    )
    conversion_40119 = cycle(
        rate=_capacity * _weight_40119 * relative_40119,
        per_cycle=[
            spend(1, myristoyl_coa),
            form(1, free_myristate),
            form(1, coa),
        ],
        publish_extent=True,
    )
    conversion_40139 = cycle(
        rate=_capacity * _weight_40139 * relative_40139,
        per_cycle=[
            spend(1, oleoyl_coa),
            form(1, oleate),
            form(1, coa),
        ],
        publish_extent=True,
    )
    conversion_40059 = cycle(
        rate=_capacity * _weight_40059 * relative_40059,
        per_cycle=[
            spend(1, decanoyl_coa),
            form(1, decanoate),
            form(1, coa),
        ],
        publish_extent=True,
    )
    conversion_30143 = cycle(
        rate=_capacity * _weight_30143 * relative_30143,
        per_cycle=[
            spend(1, octanoyl_coa),
            form(1, octanoate),
            form(1, coa),
        ],
        publish_extent=True,
    )


active = cell.stock(cytosol, "active_them4", U)
loss = 0.05 / T
assembly = homomer(
    "THEM4", cytosol, active, ((1, 1, 2),), particles=False,
    association=1 / (U * T), dissociation=0.1 / T, occupancy=0 / U,
    loss=loss, source=__doc__,
)
entry, decay, translation, initial = translated_product(
    "them4_", 31 * U / 1_000_000, True, (400 / 240) / T, assembly.chain,
)
parts = (
    entry, decay, translation,
    *assembly.parts,
    degradation(active, loss, source=__doc__),
    ActiveSite(
        enzyme=active,
        coa=pool_coa,
        decanoate=pool_decanoate,
        decanoyl_coa=pool_decanoyl_coa,
        free_myristate=pool_free_myristate,
        myristoyl_coa=pool_myristoyl_coa,
        octanoate=pool_octanoate,
        octanoyl_coa=pool_octanoyl_coa,
        oleate=pool_oleate,
        oleoyl_coa=pool_oleoyl_coa,
        palmitate=pool_palmitate,
        palmitoyl_coa=pool_palmitoyl_coa,
    ).named("bl_them4_activity"),
)
start = {**initial, **assembly.start, active: 0 * U}
