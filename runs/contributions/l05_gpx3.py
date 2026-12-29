"""P22352 RHEA:16833, PMID 1897960. PMID 21493731 reports
mouse GPX3 at selected basement membranes. Assume a compatible
human extracellular cohort sharing peroxide with peroxidasin.
Resolve only the glutathione-supported route with a local reduced
glutathione pulse, no automatic access to cytosolic GSH or GSR.

At matched LOXL2 and GSH vary secreted GPX3 and compare first
NC1 bond formation. One peroxide plus two GSH yields one GSSG
and two buffered waters. GSH plus twice GSSG stays constant.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l11_pxdn import peroxide
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class MatrixPeroxidase(Component):
    source = (
        "Count selenium-loaded sites. Lump sequential reductions into "
        "a low-substrate rate linear in GSH with rapid second transfer. "
        "Borrow PXDN unit peroxide scale of 0.25/T at unit enzyme and GSH."
    )
    sites: Stock = reads_amount(U)
    oxidant: Stock = reads_amount(U)
    thiol: Stock = reads_amount(U)
    disulfide: Stock = reads_amount(U)
    activity = parameter(0.25 / (U * U * T), nonnegative=True)
    reduce = cycle(rate=activity * sites * oxidant * thiol,
                   per_cycle=[spend(1, oxidant), spend(2, thiol), form(1, disulfide)], publish_extent=True)


active, gsh, gssg = (
    cell.stock(cytosol, name, U) for name in ("extracellular_gpx3_sites", "extracellular_gsh", "extracellular_gssg")
)
parts: tuple[Component, ...] = (
    MatrixPeroxidase(sites=active, oxidant=peroxide, thiol=gsh, disulfide=gssg).named("gpx3_matrixperoxidase"),
    synthesis(active, 0 * U / T, source="Optional local arrival of mature GPX3."),
    degradation(active, 0.05 / T, source="Assume 20 T extracellular lifetime."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (active, gsh, gssg)}
