"""O95389. Test extracellular CCN6 after secretory transit.

J Clin Invest doi:10.1172/JCI32001 supports BMP modulation by
Wisp3. Cancer Res 72:4818 Fig 4C reports human CCN6 and BMP4
binding by SPR, Kd 200 nM. Transfer only the binding measurement
to a normal extracellular pulse. Assume bound dimer unavailable
for Gremlin capture until dissociation. No integrin specificity,
mitochondrial targeting or downstream pathway sign assigned.

At fixed released BMP4 and GREM1 vary ER CCN6. Compare free coat
and GREM1 available for BMP2. One folded CCN6 equivalent travels
per coat slot. Bound state holds one CCN6 and one BMP4 dimer.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l01_ska2 import SkaPairing
from runs.contributions.l02_crim1 import ligand
from runs.contributions.l09_turnover import Access
from runs.contributions.l11_copii import Budding, SurfaceDelivery, free
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class WispContact(SkaPairing):
    source = "Assume local 200 nM/U with 1/(U T) association and 1/T escape to match SPR Kd."


er, loaded, transit, golgi, released, held = states = tuple(cell.stock(cytosol, name, U) for name in (
    "er_ccn6", "copii_ccn6", "outbound_ccn6", "golgi_ccn6", "external_ccn6", "external_ccn6_bmp4",
))
parts: tuple[Component, ...] = (
    synthesis(er, 0 * U/T, source="Optional mature luminal WISP3 input."),
    Budding(cargo=er, capacity=free, loaded=loaded, outbound=transit, arrived=golgi).named("ccn6_export"),
    SurfaceDelivery(arrived=golgi, exposed=released).named("ccn6_secretion"),
    WispContact(first=released, second=ligand, pair=held, off=1/T),
    Access(pool=released).named("external_ccn6_access"),
    degradation(released, 0.1/T, source="Assume unbound loss over ten contact intervals."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
