"""Human PDE3A (Q14432), cytoplasm-accessible cyclic nucleotide hydrolysis.

Use a single limited site population with alternative substrate weights.
Hydrogen ions and water are buffered. Neglect product inhibition.
Assume one effective active site per competent chain, rapid substrate
occupancy and independent saturation by shared secondary substrates.
Use the HPA hepatocyte RNA scale and elongation approximation in
runs.processing_clients with UniProtKB length 1141.
Initial mRNA equivalent 0.4 nCPM. A zero means conditional supply.
All turnover, loss and assembly rates are assumed.
Use the 2-chain form recorded in UniProt. Count active chain equivalents.
PMID 8155697. Assume 1 micromolar per U locally for listed apparent Km values.
Scale cGMP relative to cAMP by 0.9/6.1 from the measured Vmax values.
RHEA:25277 camp to amp. Km 0.2 micromolar.
RHEA:16957 cgmp to gmp. Km 0.3 micromolar.
"""

from cellmodel import Component, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.processing_clients import translated_product
from runs.protein_turnover import degradation
from runs.oligomerization import homomer
from runs.contributions.l05_dtd1 import amp as pool_amp
from runs.contributions.l06_adrb1 import camp as pool_camp
from runs.contributions.l10_cyclase import cgmp as pool_cgmp
from runs.contributions.l03_pde1a import gmp as pool_gmp


class ActiveSite(Component):
    source = __doc__
    enzyme: Stock = reads_amount(U)
    amp: Stock = reads_amount(U)
    camp: Stock = reads_amount(U)
    cgmp: Stock = reads_amount(U)
    gmp: Stock = reads_amount(U)
    turnover = parameter(1 / T, nonnegative=True)
    half_25277 = parameter(0.2 * U, within=(0.0001, 1000))
    _weight_25277 = camp / half_25277
    half_16957 = parameter(0.3 * U, within=(0.0001, 1000))
    relative_16957 = parameter(0.1475 * U / U, nonnegative=True)
    _weight_16957 = cgmp / half_16957
    _capacity = (
        turnover * enzyme / (
            1
            + _weight_25277
            + _weight_16957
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
    conversion_16957 = cycle(
        rate=_capacity * _weight_16957 * relative_16957,
        per_cycle=[
            spend(1, cgmp),
            form(1, gmp),
        ],
        publish_extent=True,
    )


active = cell.stock(cytosol, "active_pde3a", U)
loss = 0.05 / T
assembly = homomer(
    "PDE3A", cytosol, active, ((1, 1, 2),), particles=False,
    association=1 / (U * T), dissociation=0.1 / T, occupancy=0 / U,
    loss=loss, source=__doc__,
)
entry, decay, translation, initial = translated_product(
    "pde3a_", 0.4 * U / 1_000_000, True, (400 / 1141) / T, assembly.chain,
)
parts = (
    entry, decay, translation,
    *assembly.parts,
    degradation(active, loss, source=__doc__),
    ActiveSite(
        enzyme=active,
        amp=pool_amp,
        camp=pool_camp,
        cgmp=pool_cgmp,
        gmp=pool_gmp,
    ).named("bl_pde3a_activity"),
)
start = {**initial, **assembly.start, active: 0 * U}
