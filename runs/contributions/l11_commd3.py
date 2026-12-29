"""Vary COMMD3 message at fixed COMMD8 message and monitor GRK6
recruitment, endosomal Commander, Notch recycling and free proteasome.
Each translated chain enters the existing free stock. Count occupied
slots and peptide equivalents with each chain, plus one each per
COMMD3/8 complex, GRK6 contact or assembled Commander.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions import translation as tr
from runs.contributions.l09_erad import Delivery
from runs.contributions.l09_turnover import Process, free
from runs.contributions.l11_commd6 import three, eight
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class OrphanRemoval(Delivery):
    source = (
        "Q9UBI1 PMID 31088898 reciprocal stabilization of COMMD3 "
        "and COMMD8, proteasomal removal in absence of partner. "
        "Assume either GRK6 scaffold pairing or assembly intermediates "
        "in Commander protect from loss. Use 0.5/(U T) soluble client "
        "capture, folding recognition and any prior tagging into this "
        "step. l11_commd8 shares free chains. No extra synthesis or "
        "turnover assigned to intact complexes."
    )


def supply(label: str, chain: Stock) -> tuple[tuple[Component, ...], tuple[Stock, ...]]:
    message, inactive, busy, occupied, products = states = tuple(
        cell.stock(cytosol, label + "_" + name, U)
        for name in ("mrna", "inactive_mrna", "ribosomes", "proteasome", "peptide_equivalents")
    )
    return (
        tr.MessageDecay(message=message, inactive=inactive).named(label + "_decay"),
        tr.Translation(message=message, free=tr.free, engaged=busy, product=chain).named(label + "_translation"),
        OrphanRemoval(extracted=chain, available=free, occupied=occupied).named(label + "_removal"),
        Process(bound=occupied, free=free, products=products).named(label + "_proteolysis"),
    ), states


first, a = supply("commd3", three)
second, b = supply("commd8", eight)
parts: tuple[Component, ...] = (*first, *second)
start: dict[Stock, Quantity] = {s: 0 * U for s in (*a, *b)}
