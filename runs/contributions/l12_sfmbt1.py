"""PMID 23349461 supports Sfmbt1 interaction with MyoD and
association with CtBP-containing repression machinery in myogenesis.
Transfer to the existing human MYOD1:TCF12 promoter state. Select
CtBP1 as the limiting competent corepressor equivalent. Represent
repression as reversible delay of CHD2 recruitment, with no inferred
histone chemistry or persistent silencing.

Vary SFMBT1 at fixed CtBP1 and compare MYOG priming with CtBP1
availability for ZEB1. Count both states toward MYOG sites, MyoD
dimers and SFMBT1. Only retained holds CtBP1.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l07_ctbp import CtBPContact, ctbp1
from runs.contributions.l07_myog import occupied
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation, synthesis


class MyogRepression(CtBPContact):
    source = (
        "Assume one SFMBT1 per occupied site, then one CtBP1 unit. "
        "Release in reverse order. Borrow CHD2 and CtBP1 encounter "
        "1/(U T) and release 0.5/T. No direct CtBP contact required."
    )


reader, held, retained = states = tuple(
    cell.stock(nucleus, name, U) for name in
    ("free_sfmbt1", "myog_myod_sfmbt1", "myog_myod_sfmbt1_ctbp1")
)
parts: tuple[Component, ...] = (
    MyogRepression(reader=reader, free=occupied, bound=held).named("myog_sfmbt1_binding"),
    MyogRepression(reader=ctbp1, free=held, bound=retained).named("myog_ctbp1_capture"),
    RemodelerAccess(pool=reader).named("free_sfmbt1_access"),
    RemodelerAccess(pool=held).named("myog_sfmbt1_access"),
    synthesis(reader, 0 * U / T, source="Conditional nuclear SFMBT1 delivery."),
    degradation(reader, 0.1 / T, source="Match 10 T free CtBP1 lifetime with bound protection."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
