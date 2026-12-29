"""R-HSA-8944242. PMID 17331945 and PMC3242791 describe distinct
thin extracellular fibrils and growth plate matrix in mice. Select an
optional human cartilage cohort. Keep this fibril stock separate from
type II/XI sites. Compare type II export and type X mat delivery under
competition for free COPII slots at fixed available cartilage chains.

Follow recruitment to existing growing ends. Count incorporated
trimer equivalents, not fibrils. Every stage beyond free chain counts
three chains, and only loaded counts toward the coat balance.
"""
from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, reads_amount
from runs.contributions.l02_col3a1 import ProcollagenHomotrimer
from runs.contributions.l11_copii import Budding, SurfaceDelivery, free
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class TypeXXVIITrimer(ProcollagenHomotrimer):
    source = "R-HSA-8944242. Assume effective 1 U/T assembly at 3 U processed chains."


class ThinFibrilGrowth(Component):
    source = (
        "PMID 17331945. Assume stable extracellular ends over the pulse, "
        "lumping processing and recruitment into a 2 T mean wait as "
        "for type X mat exchange. Omit nucleation."
    )
    secreted: Stock = reads_amount(U)
    incorporated: Stock = reads_amount(U)
    capture = parameter(0.5 / T, nonnegative=True)
    grow = flow(source=secreted, target=incorporated, rate=capture * secreted, publish_total=True)


chain, folded, loaded, outbound, golgi, secreted, fibril = states = tuple(
    cell.stock(cytosol, "col27a1_" + label, U)
    for label in ("er_chain", "er_trimer", "loaded", "outbound", "golgi", "secreted", "thin_fibril")
)
parts: tuple[Component, ...] = (
    TypeXXVIITrimer(chain=chain, trimer=folded),
    Budding(cargo=folded, capacity=free, loaded=loaded, outbound=outbound,
            arrived=golgi).named("type_xxvii_export"),
    SurfaceDelivery(arrived=golgi, exposed=secreted).named("type_xxvii_delivery"),
    ThinFibrilGrowth(secreted=secreted, incorporated=fibril),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
