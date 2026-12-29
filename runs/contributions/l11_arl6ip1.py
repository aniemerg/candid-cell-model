"""Under permissive PKC vary ER ARL6IP1 at matched addicsin.
Compare glutamate and aspartate transport by delivered EAAT3.
Count each retained unit with EAAT3 and addicsin. Each sequestered
unit retains both regulatory partners, each loaded unit one coat.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l08_eaat3 import carrier
from runs.contributions.l09_turnover import Access
from runs.contributions.l11_copii import Budding, SurfaceDelivery, free
from runs.contributions.l12_tgfb1i1 import InhibitorBinding
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class AddicsinContact(InhibitorBinding):
    source = (
        "Q15041 PMID 18684713 intracellular ARL6IP1-addicsin "
        "association and PKC-dependent EAAC1 modulation. PMID 18167356 "
        "GTRAP3-18 delays EAAC1 ER exit. Test whether mutually "
        "exclusive engagement of one effective addicsin site relieves "
        "that delay. Assume permissive PKC without direct modification "
        "or change in surface affinity. Borrow 1 T unit encounter, "
        "2 T dwell and generic COPII export and Golgi dispatch for "
        "folded transporter equivalents. Preserve EAAT3 ion coupling."
    )


regulator, addicsin, sequestered, retained, er, loaded, outbound, golgi = states = tuple(
    cell.stock(cytosol, name, U) for name in (
        "er_arl6ip1", "er_arl6ip5", "er_arl6ip1_arl6ip5", "er_addicsin_eaat3",
        "er_eaat3", "copii_eaat3", "outbound_eaat3", "golgi_eaat3",
    )
)
parts: tuple[Component, ...] = (
    AddicsinContact(inhibitor=regulator, partner=addicsin, bound=sequestered).named("arl6ip1_capture"),
    AddicsinContact(inhibitor=addicsin, partner=er, bound=retained).named("eaat3_retention"),
    Access(pool=er).named("er_eaat3_access"),
    Budding(cargo=er, capacity=free, loaded=loaded, outbound=outbound, arrived=golgi).named("eaat3_export"),
    SurfaceDelivery(arrived=golgi, exposed=carrier).named("eaat3_delivery"),
    *(part for protein, name in ((regulator, "arl6ip1"), (addicsin, "arl6ip5")) for part in (
        Access(pool=protein).named(name + "_access"),
        synthesis(protein, 0 * U / T, source="Optional ER regulatory cohort."),
        degradation(protein, 0.1 / T, source="Borrow EAAT3 10 T mean lifetime for free protein."),
    )),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
