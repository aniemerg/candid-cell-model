"""Placental secretory pulse. PMC3325480 CSH1 and CSH2 encode
identical mature placental lactogen, so use the existing extracellular
stock and zinc-replete binding convention. Compare placental GH2
delivery across CSH2 transcript pulses. Count one ribosome and channel
per busy template and one coat slot per loaded hormone. The producer
comparison excludes recipient PRLR, which can separately use the
external hormone. No direct maternal cell coupling is implied.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions import l06_secretory as entry, l11_copii as coat, translation as tr
from runs.contributions.l11_csh1 import offered
from runs.contributions.l11_yipf6 import FgfSecretion
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class PlacentalEntry(entry.LuminalTransit):
    source = (
        "P0DML3 PMID 6930851 ER targeting. Assume mature hormone "
        "production through SEC61 at the generic soluble cargo scale "
        "1/(U² T) and 1 T transit, with signal cleavage and folding "
        "implicit. Borrow soluble export via one COPII slot and "
        "0.5/T constitutive secretion. No required OST-B step."
    )


def secretion(label: str, external: Stock) -> tuple[tuple[Component, ...], tuple[Stock, ...]]:
    message, inactive, busy, er, loaded, outbound, golgi = states = tuple(
        cell.stock(cytosol, label + "_" + name, U) for name in (
            "mrna", "inactive_mrna", "sec61_80s", "er", "copii", "outbound", "golgi",
        )
    )
    return (
        tr.MessageDecay(message=message, inactive=inactive).named(label + "_decay"),
        PlacentalEntry(template=message, channel=entry.site, ribosome=entry.free, complex_=busy,
                       lumen=er).named(label + "_entry"),
        coat.Budding(cargo=er, capacity=coat.free, loaded=loaded, outbound=outbound,
                     arrived=golgi).named(label + "_export"),
        FgfSecretion(golgi=golgi, exterior=external).named(label + "_secretion"),
    ), states


parts: tuple[Component, ...]
parts, states = secretion("csh2", offered)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
