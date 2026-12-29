"""Compare retrograde fusion and RIC1 recruitment when adding Golgins.

Count one vesicle, two preassembled dimers and a GTP-Rab33B per
bridged unit. Handoff supplies the existing COG-bound state. Only
fusion consumes a ready SNARE set. Preserve direct COG capture for
other carriers. The optional branch can withhold vesicles from it.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share, spend
from runs.contributions.l11_cog import mobile, cog, held
from runs.contributions.l11_ric1_rab33 import active
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class GolginBridge(Component):
    source = (
        "R-HSA-8847544. PMID 20874812 supports COPI golgin-84 contact "
        "with COG before SNARE assembly. Select membrane CUX1 isoform "
        "CASP, distinct from nuclear CUX1. Assume one medial GTP-Rab33B "
        "for this route, released unchanged at COG capture. Use one "
        "stable dimer each and an effective capture at unit inputs in "
        "1 T as for COG, 2 T escape and access above two pools/T shared. "
        "PMIDs 35579278 and 29449567 total hepatocyte COG chain counts "
        "and lifetimes cannot specify assembled octamers or site reuse."
    )
    vesicle: Stock = reads_amount(U)
    casp: Stock = reads_amount(U)
    golgin: Stock = reads_amount(U)
    rab: Stock = reads_amount(U)
    bridged: Stock = reads_amount(U)
    cog: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    limit = parameter(2 / T, nonnegative=True)
    access = share(vesicle, capacity=limit * vesicle, grant=proportional)
    exits = share(bridged, capacity=limit * bridged, grant=proportional)
    docking = parameter(1 / (U * U * U * T), nonnegative=True)
    escape = parameter(0.5 / T, nonnegative=True)
    capture = parameter(1 / (U * T), nonnegative=True)
    dock = cycle(rate=docking * vesicle * casp * golgin * rab,
                 per_cycle=[move(1, vesicle, bridged), spend(1, casp), spend(1, golgin), spend(1, rab)])
    leave = cycle(rate=escape * bridged,
                  per_cycle=[move(1, bridged, vesicle), form(1, casp), form(1, golgin), form(1, rab)])
    handoff = cycle(rate=capture * bridged * cog,
                    per_cycle=[move(1, bridged, held), spend(1, cog), form(1, casp),
                               form(1, golgin), form(1, rab)], publish_extent=True)


casp = cell.stock(cytosol, "medial_golgi_casp_dimer", U)
golgin = cell.stock(cytosol, "available_golgin84_dimer", U)
bridged = cell.stock(cytosol, "golgin84_casp_rab33b_carrier", U)
parts: tuple[Component, ...] = (
    GolginBridge(vesicle=mobile, casp=casp, golgin=golgin, rab=active, bridged=bridged,
                 cog=cog, held=held),
)
start: dict[Stock, Quantity] = {casp: 0 * U, golgin: 0 * U, bridged: 0 * U}
