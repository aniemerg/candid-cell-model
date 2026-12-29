"""Soluble ZEB1:CtBP can reach the same repressed CDH1 footprint.

R-HSA-9765973, PMID 10359772. Multiple ZEB contacts support either
paralog. Lump them into one functional corepressor unit as for the
DNA-first route. Assume reversible preassociation and intact promoter
release. Match both binding orders in affinity and chromatin gating.
No second copy of the repressed promoter. Only free subunits turn over.

At equal ZEB1 compare 0 and 0.5 U CtBP1 with limiting CtBP2. Track
soluble pairs, recruitment to CDH1 and free ZEB1 available for the
BRG1-compatible route. Sum each CtBP across free, paired and promoter
states. Count both soluble pairs toward ZEB1 but neither as DNA.
"""
from cellmodel import Component, Quantity, Stock, U
from runs import accessibility as ac
from runs.contributions.l04_zeb2 import vacant
from runs.contributions.l07_ctbp import CtBPContact, ctbp1, ctbp2, one, two
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.contributions.l07_zeb1 import ZEB1Binding, free
from runs.nuclear_inventory import cell, nucleus


class SolublePair(CtBPContact):
    source = "PMID 10359772. Reuse the 1/(U T) and 0.5/T nuclear CtBP binding pair."


class PairedEntry(ZEB1Binding):
    source = "Assume ZEB1 binding kinetics unchanged by recruitment order, including 2 T dwell."


first = cell.stock(nucleus, "soluble_zeb1_ctbp1", U)
second = cell.stock(nucleus, "soluble_zeb1_ctbp2", U)
start: dict[Stock, Quantity] = {first: 0 * U, second: 0 * U}
parts: tuple[Component, ...] = tuple(
    part for i, factor, pair, occupied in ((1, ctbp1, first, one), (2, ctbp2, second, two))
    for part in (
        SolublePair(reader=factor, free=free, bound=pair).named(f"soluble_ctbp{i}_capture"),
        PairedEntry(free=pair, vacant=vacant, bound=occupied, opened=ac.opened,
                    closed=ac.closed).named(f"ctbp{i}_zeb1_promoter_entry"),
        RemodelerAccess(pool=pair).named(f"soluble_zeb1_ctbp{i}_access"),
        RemodelerAccess(pool=occupied).named(f"occupied_zeb1_ctbp{i}_access"),
    )
)
