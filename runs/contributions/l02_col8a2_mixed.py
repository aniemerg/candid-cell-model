"""P25067 COL8A2. Mixed type VIII trimers beside the homotrimers.

l02_col8a1 follows alpha1(VIII) and alpha2(VIII) homotrimers
separately and excludes mixed molecules (PMID 14990571). In vitro
co-translation of the two human chains gave heterotrimers of both
compositions, with the ratio following chain supply (PMID 11331207).
Whether tissue type VIII is mostly mixed is not settled by either.

Physical step: in the ER one alpha2 folds with two alpha1, or two
alpha2 with one alpha1. Both draw on the chains the homotrimers use,
so adding COL8A2 to a cell making COL8A1 now lowers alpha1
homotrimers and their four-trimer clusters as well as taking coat.
Mixed trimers leave through shared COPII and are secreted. Their
higher-order assembly is not assigned, because the tetrahedron model
was proposed for homotrimers.

Per mixed trimer count three chains in the stated ratio, and one
coat slot while loaded. No chain supply is added here.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, parameter, reads_amount, spend
from runs.contributions.l02_col8a1 import chains
from runs.contributions.l11_copii import Budding, free
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class MixedTypeVIII(Component):
    source = (
        "Assume the chains are interchangeable in association. With "
        "the homotrimer constant k = 1/27 per U2 T acting on c^3, "
        "random choice gives 3 k a^2 b and 3 k a b^2 for the two "
        "mixed forms. PMID 11331207 supports both forms but gives "
        "no rate. Borrow 2 T secretion from the homotrimer route."
    )
    major: Stock = reads_amount(U)
    minor: Stock = reads_amount(U)
    trimer: Stock = reads_amount(U)
    golgi: Stock = reads_amount(U)
    secreted: Stock = reads_amount(U)
    association = parameter((3 / 27) / (U * U * T), nonnegative=True)
    transit = parameter(0.5 / T, nonnegative=True)
    assemble = cycle(rate=association * major * major * minor,
                     per_cycle=[spend(2, major), spend(1, minor), form(1, trimer)],
                     publish_extent=True)
    secrete = flow(source=golgi, target=secreted, rate=transit * golgi, publish_total=True)


parts: tuple[Component, ...] = ()
start: dict[Stock, Quantity] = {}
for label, major, minor in (("a1a1a2", "col8a1", "col8a2"), ("a1a2a2", "col8a2", "col8a1")):
    folded, loaded, outbound, golgi, secreted = states = tuple(
        cell.stock(cytosol, "col8_" + label + "_" + stage, U)
        for stage in ("er_trimer", "loaded", "outbound", "golgi", "secreted")
    )
    parts += (
        MixedTypeVIII(major=chains[major], minor=chains[minor], trimer=folded,
                      golgi=golgi, secreted=secreted).named("l02_col8_" + label + "_assembly"),
        Budding(cargo=folded, capacity=free, loaded=loaded, outbound=outbound,
                arrived=golgi).named("l02_col8_" + label + "_export"),
    )
    start.update({s: 0 * U for s in states})
