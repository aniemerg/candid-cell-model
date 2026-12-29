"""P20645. Close the CD-MPR cycle after the Rab31 export step.
PMID 10811610 reports impaired endosome-to-TGN MPR46 recycling in
mouse mu1A-deficient cells. Borrow dependence for the optional neuronal
AP1A pool. Recycled sites can capture another uncovered IDS equivalent.
Sum TGN free, loaded, endosomal and retrieving sites. Only loaded
contains cargo. No transfer of CD-MPR sites to the CI-MPR inventory.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l09_clvs1 import adaptor
from runs.contributions.l11_rin3 import arrived, receptor
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class MprRetrieval(Component):
    source = (
        "Assume one AP1A sorting unit per occupied carrier site, "
        "1/(U T) capture as in Rab31 cargo loading, 1 T effective "
        "return including uncoating and fusion. Reserve adaptor "
        "throughout transit. Other coat factors assumed permissive."
    )
    available: Stock = reads_amount(U)
    endosome: Stock = reads_amount(U)
    occupied: Stock = reads_amount(U)
    tgn: Stock = reads_amount(U)
    capture = parameter(1 / (U * T), nonnegative=True)
    transit = parameter(1 / T, nonnegative=True)
    select = cycle(rate=capture * available * endosome,
                   per_cycle=[move(1, endosome, occupied), spend(1, available)])
    recycle = cycle(rate=transit * occupied, per_cycle=[move(1, occupied, tgn), form(1, available)],
                    publish_extent=True)


retrieving = cell.stock(cytosol, "returning_ap1a_cd_mpr", U)
parts: tuple[Component, ...] = (
    MprRetrieval(available=adaptor, endosome=arrived, occupied=retrieving, tgn=receptor),
)
start: dict[Stock, Quantity] = {retrieving: 0 * U}
