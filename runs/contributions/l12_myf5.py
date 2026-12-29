"""P13349. PMID 11784084 reports density-dependent induction of
endogenous myogenin by Myf5 in human cell derivatives. Restrict
to a permissive, high-density myogenic context. Assume E47 is the
available E-protein and use the existing H3.3-primed promoter.
No new priming or post-transcriptional machinery.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs import accessibility as ac
from runs.contributions import transcription as tx
from runs.contributions.l07_e47 import chain
from runs.contributions.l07_myog import primed
from runs.contributions.l07_myogenin import MyogenicPair, MyogenicSite, MyogenicOutput, message
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation, synthesis


class Myf5Pair(MyogenicPair):
    source = "Assume myogenin-like E47 pairing at 1/(U T) and 2 T residence."


class Myf5Site(MyogenicSite):
    source = (
        "Assume one permissive MYOG footprint shared with MyoD "
        "and SIX4 routes. Borrow MyoD 1/(U T) binding, 2 T dwell "
        "and productive output only in the high-density limit."
    )


free, pair, held = (cell.stock(nucleus, name, U) for name in (
    "available_myf5", "myf5_e47", "myog_h33_myf5_e47",
))
parts: tuple[Component, ...] = (
    Myf5Pair(reader=free, free=chain, bound=pair),
    Myf5Site(free=pair, vacant=primed, bound=held, opened=ac.opened, closed=ac.closed),
    MyogenicOutput(productive=ac.productive, actb=tx.actb_available, aldh2=tx.aldh2_available,
                   available=held, message=message).named("myf5_myog_tx"),
    RemodelerAccess(pool=free).named("myf5_monomer_access"),
    RemodelerAccess(pool=pair).named("myf5_e47_access"),
    synthesis(free, 0 * U / T, source="Optional nuclear myogenic MYF5 supply."),
    degradation(free, 0.1 / T, source="Assume 10 T free lifetime matching MyoD."),
)
# At fixed E47 vary MYF5 and compare myogenin production with MIR206
# occupancy. Pair and held both retain E47. Held retains one primed site.
start: dict[Stock, Quantity] = {s: 0 * U for s in (free, pair, held)}
