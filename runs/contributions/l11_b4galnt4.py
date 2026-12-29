"""Compare secreted LacdiNAc and LacNAc under different coat loads.

Count newly synthesized B4GALNT4 across ER, occupied COPII, outbound
and active Golgi enzyme. Count secretory glycopeptides across both
routes. One UDP-GalNAc releases one UDP per LacdiNAc end.
"""
from cellmodel import Component, Quantity, Stock, U, T
from runs.contributions import l11_copii as coat
from runs.contributions.l01_galnt1 import donor
from runs.contributions.l03_dystroglycan import golgi_stock, udp
from runs.contributions.l11_b4galnt3 import product
from runs.contributions.l11_b4galt1 import substrate
from runs.contributions.l12_lactose import GalTransfer
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class LacdiNAcFour(GalTransfer):
    source = (
        "Q76KP1 RHEA:20493 PMID 15044014. PMC13835245 recombinant "
        "assays and HEK293 localization show distinct branch preferences "
        "and partial ER localization of B4GALNT4. Assume a compatible "
        "shared N-glycan branch and Golgi-only access after COPII "
        "delivery. Borrow B4GALNT3 dilute unit rate, buffered H+. "
        "Include shedding in effective loss. Exclude pooled LH sites."
    )


er, loaded, outbound = (
    cell.stock(cytosol, label, U) for label in
    ("er_b4galnt4", "copii_b4galnt4", "outbound_b4galnt4")
)
active = golgi_stock("active_b4galnt4")
parts: tuple[Component, ...] = (
    coat.Budding(cargo=er, capacity=coat.free, loaded=loaded, outbound=outbound,
                 arrived=active).named("b4galnt4_export"),
    LacdiNAcFour(active=active, donor=donor, acceptor=substrate, product=product, released=udp),
    synthesis(er, 0 * U / T, source="Optional ER cohort before Golgi processing."),
    degradation(active, 0.05 / T, source="Borrow effective B4GALNT3 lifetime of 20 T."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (er, loaded, outbound, active)}
