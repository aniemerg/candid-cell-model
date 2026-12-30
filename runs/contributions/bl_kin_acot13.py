"""Human ACOT13 (Q9NPJ3), cytosol-accessible fatty acyl thioester hydrolysis.

Use a single limited site population with alternative substrate weights.
Hydrogen ions and water are buffered. Neglect product inhibition.
Assume one effective active site per competent chain, rapid substrate
occupancy and independent saturation by shared secondary substrates.
Use the HPA hepatocyte RNA scale and elongation approximation in
runs.processing_clients with UniProtKB length 140.
Initial mRNA equivalent 239.2 nCPM. A zero means conditional supply.
All turnover, loss and assembly rates are assumed.
Use the 4-chain form recorded in UniProt. Count active chain equivalents.
PMID 19170545. Assume 10 micromolar per U locally for listed apparent Km values.
RHEA:40059 decanoyl_coa to decanoate. Km 4.9 micromolar.
RHEA:30143 octanoyl_coa to octanoate. Km 26 micromolar.
RHEA:40111 butyryl_coa to butyrate. Km 600 micromolar.
RHEA:40115 hexanoyl_coa to hexanoate. Km 70 micromolar.
RHEA:40119 myristoyl_coa to free_myristate. Km 9 micromolar.
RHEA:16645 palmitoyl_coa to palmitate. Km 16 micromolar.
RHEA:40139 oleoyl_coa to oleate. Km 9 micromolar.
"""

from cellmodel import Component, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.processing_clients import translated_product
from runs.protein_turnover import degradation
from runs.oligomerization import homomer
from runs.contributions.l08_mct1_pair import butyrate as pool_butyrate
from runs.contributions.l06_echdc1 import short as pool_butyryl_coa
from runs.contributions.l01_naa80 import coa as pool_coa
from runs.contributions.l06_acot7_c10 import acid as pool_decanoate
from runs.contributions.l06_decanoyl import chain as pool_decanoyl_coa
from runs.contributions.l10_abhd3 import myristate as pool_free_myristate
from runs.contributions.l10_octanal import hexanoate as pool_hexanoate
from runs.contributions.l05_acot12_c6 import ester as pool_hexanoyl_coa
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
    butyrate: Stock = reads_amount(U)
    butyryl_coa: Stock = reads_amount(U)
    coa: Stock = reads_amount(U)
    decanoate: Stock = reads_amount(U)
    decanoyl_coa: Stock = reads_amount(U)
    free_myristate: Stock = reads_amount(U)
    hexanoate: Stock = reads_amount(U)
    hexanoyl_coa: Stock = reads_amount(U)
    myristoyl_coa: Stock = reads_amount(U)
    octanoate: Stock = reads_amount(U)
    octanoyl_coa: Stock = reads_amount(U)
    oleate: Stock = reads_amount(U)
    oleoyl_coa: Stock = reads_amount(U)
    palmitate: Stock = reads_amount(U)
    palmitoyl_coa: Stock = reads_amount(U)
    turnover = parameter(1 / T, nonnegative=True)
    half_40059 = parameter(0.49 * U, within=(0.0001, 1000))
    _weight_40059 = decanoyl_coa / half_40059
    half_30143 = parameter(2.6 * U, within=(0.0001, 1000))
    _weight_30143 = octanoyl_coa / half_30143
    half_40111 = parameter(60 * U, within=(0.0001, 1000))
    _weight_40111 = butyryl_coa / half_40111
    half_40115 = parameter(7 * U, within=(0.0001, 1000))
    _weight_40115 = hexanoyl_coa / half_40115
    half_40119 = parameter(0.9 * U, within=(0.0001, 1000))
    _weight_40119 = myristoyl_coa / half_40119
    half_16645 = parameter(1.6 * U, within=(0.0001, 1000))
    _weight_16645 = palmitoyl_coa / half_16645
    half_40139 = parameter(0.9 * U, within=(0.0001, 1000))
    _weight_40139 = oleoyl_coa / half_40139
    _capacity = (
        turnover * enzyme / (
            1
            + _weight_40059
            + _weight_30143
            + _weight_40111
            + _weight_40115
            + _weight_40119
            + _weight_16645
            + _weight_40139
        )
    )
    conversion_40059 = cycle(
        rate=_capacity * _weight_40059,
        per_cycle=[
            spend(1, decanoyl_coa),
            form(1, decanoate),
            form(1, coa),
        ],
        publish_extent=True,
    )
    conversion_30143 = cycle(
        rate=_capacity * _weight_30143,
        per_cycle=[
            spend(1, octanoyl_coa),
            form(1, octanoate),
            form(1, coa),
        ],
        publish_extent=True,
    )
    conversion_40111 = cycle(
        rate=_capacity * _weight_40111,
        per_cycle=[
            spend(1, butyryl_coa),
            form(1, butyrate),
            form(1, coa),
        ],
        publish_extent=True,
    )
    conversion_40115 = cycle(
        rate=_capacity * _weight_40115,
        per_cycle=[
            spend(1, hexanoyl_coa),
            form(1, hexanoate),
            form(1, coa),
        ],
        publish_extent=True,
    )
    conversion_40119 = cycle(
        rate=_capacity * _weight_40119,
        per_cycle=[
            spend(1, myristoyl_coa),
            form(1, free_myristate),
            form(1, coa),
        ],
        publish_extent=True,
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
    conversion_40139 = cycle(
        rate=_capacity * _weight_40139,
        per_cycle=[
            spend(1, oleoyl_coa),
            form(1, oleate),
            form(1, coa),
        ],
        publish_extent=True,
    )


active = cell.stock(cytosol, "active_acot13", U)
loss = 0.025 / T
assembly = homomer(
    "ACOT13", cytosol, active, ((1, 1, 2), (2, 2, 4)), particles=False,
    association=1 / (U * T), dissociation=0.1 / T, occupancy=0 / U,
    loss=loss, source=__doc__,
)
entry, decay, translation, initial = translated_product(
    "acot13_", 239.2 * U / 1_000_000, True, (400 / 140) / T, assembly.chain,
)
parts = (
    entry, decay, translation,
    *assembly.parts,
    degradation(active, loss, source=__doc__),
    ActiveSite(
        enzyme=active,
        butyrate=pool_butyrate,
        butyryl_coa=pool_butyryl_coa,
        coa=pool_coa,
        decanoate=pool_decanoate,
        decanoyl_coa=pool_decanoyl_coa,
        free_myristate=pool_free_myristate,
        hexanoate=pool_hexanoate,
        hexanoyl_coa=pool_hexanoyl_coa,
        myristoyl_coa=pool_myristoyl_coa,
        octanoate=pool_octanoate,
        octanoyl_coa=pool_octanoyl_coa,
        oleate=pool_oleate,
        oleoyl_coa=pool_oleoyl_coa,
        palmitate=pool_palmitate,
        palmitoyl_coa=pool_palmitoyl_coa,
    ).named("bl_acot13_activity"),
)
start = {**initial, **assembly.start, active: 0 * U}
