"""Optional PCSK9-responsive secretory context as in l08_ldlr.

R03 Q8NBP7 GO:0004252. PMC3793591 describes ER autocleavage and
retention of the prosegment. Track the resulting associated pair as one
cargo. PMID 17537735, human HepG2 cells, distinguishes this requirement
from extracellular receptor sorting, which needs no LDLR hydrolysis.
Membrane stages follow the l02_fkbp10 compartment convention.
"""

from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, reads_amount
from runs.contributions import l11_copii as coat
from runs.contributions.l08_ldlr import ligand
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class SelfProcessing(Component):
    source = (
        "Q8NBP7. One competent zymogen is both enzyme and substrate, "
        "so intramolecular processing is first order. Assume 1 T mean "
        "maturation and borrow the 2 T Golgi transit of procollagen. "
        "Ignore unprocessed loss over this short closed pulse."
    )
    precursor: Stock = reads_amount(U)
    mature: Stock = reads_amount(U)
    golgi: Stock = reads_amount(U)
    surface: Stock = reads_amount(U)
    cleavage = parameter(1 / T, nonnegative=True)
    transit = parameter(0.5 / T, nonnegative=True)
    process = flow(source=precursor, target=mature, rate=cleavage * precursor, publish_total=True)
    deliver = flow(source=golgi, target=surface, rate=transit * golgi, publish_total=True)


precursor, mature, loaded, outbound, golgi = (
    cell.stock(cytosol, "pcsk9_" + stage, U)
    for stage in ("er_precursor", "er_processed", "coat_loaded", "outbound", "golgi")
)
processing = SelfProcessing(precursor=precursor, mature=mature, golgi=golgi, surface=ligand)
export = coat.Budding(cargo=mature, capacity=coat.free, loaded=loaded,
                      outbound=outbound, arrived=golgi).named("pcsk9_export")
parts: tuple[Component, ...] = (processing, export)
# Supply precursor for the secretory comparison. These five stocks plus
# cumulative delivery recover the initial pulse, including when coat is scarce.
start: dict[Stock, Quantity] = {s: 0 * U for s in (precursor, mature, loaded, outbound, golgi)}
