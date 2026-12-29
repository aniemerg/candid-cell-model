"""Q8N9N8. Human structures and functional data, doi:10.1038/s41586-020-2929-x,
place EIF1AD on late pre-40S and support efficient 18S-E processing.
Resolve the increment in productive cleavage on RIOK1-bound particles.
NOB1 remains the nuclease. Compare mature 40S and NOB1-PNO1 return
at fixed RPS26. Both exits release one trailer and one phosphate
from previously bound ATP. GDP is not involved. Initiation receives
the mature particle only after existing RIOK1 departure.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions import l05_riok1 as rio
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class AssistedProcessing(Component):
    source = (
        "Assume the accessible cytoplasmic EIF1AD fraction exchanges "
        "rapidly relative to cleavage. Keep LRRC47 permissive. Add a "
        "maximum of one basal cleavage hazard at saturation, with "
        "half response at the 0.25 U RIOK1 pool scale."
    )
    helper: Stock = reads_amount(U)
    particle: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    returned: Stock = reads_amount(U)
    spacer: Stock = reads_amount(U)
    phosphate: Stock = reads_amount(U)
    midpoint = parameter(0.25 * U, within=(0.001, 1000))
    extend = cycle(
        rate=rio.route.cleavage * particle * helper / (midpoint + helper),
        per_cycle=[move(1, particle, product), form(1, returned), form(1, spacer), form(1, phosphate)],
        publish_extent=True,
    )


active = cell.stock(cytosol, "available_eif1ad", U)
parts: tuple[Component, ...] = (
    AssistedProcessing(helper=active, particle=rio.locked, product=rio.cleaved, returned=rio.sets,
                       spacer=rio.trailer, phosphate=rio.phosphate_c),
    Access(pool=rio.locked).named("riok1_cleavage_access"),
    synthesis(active, 0 * U / T, source="Conditional delivery to cytosolic pre-40S."),
    degradation(active, 0.1 / T, source="Borrow free RIOK1 lifetime 10 T."),
)
start: dict[Stock, Quantity] = {active: 0 * U}
