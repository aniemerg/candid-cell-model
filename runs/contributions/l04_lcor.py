"""PMC2781583 Fig 7C. T47D expression data support attenuation
of progesterone-responsive FKBP5 by LCoR and CtBP1. Assume a
permissive human PR-positive setting and use the short receptor
corepressor, distinct from PALI1. Reuse the existing FKBP5 site
weight as one effective enhancer in place of the AR context.
Assume one LCoR:CtBP1 module suffices to pause induced output.
Direct occupancy of this specific enhancer remains a hypothesis.

At matched liganded PGR and FKBP5 sites compare LCoR pulses for
FKBP51 loading on HSP90 and CtBP1 available to ZEB1. Both DNA
states hold one receptor dimer and site. Free and recruited pair
each contain one LCoR and CtBP1. No additional Pol II weight.
"""
from cellmodel import Component, Quantity, Stock, U
from runs import accessibility as ac
from runs.contributions import l04_pgr_jab1 as pgr, l07_ctbp as core, l07_foxh1 as locus, transcription as tx
from runs.nuclear_inventory import cell, nucleus


class PrFootprint(locus.FkbpSite):
    source = "Borrow accessible FKBP5 site encounter and dwell from the AR branch."


class PrOutput(locus.FkbpOutput):
    source = "Assume equal productive weight per unblocked site in each hormone context."


free, pair, occupied, blocked = states = tuple(
    cell.stock(nucleus, name, U) for name in (
        "available_lcor", "lcor_ctbp1", "fkbp5_pgr", "fkbp5_pgr_lcor_ctbp1",
    )
)
parts: tuple[Component, ...] = (
    *(pgr.Access(pool=stock).named("lcor_" + key) for key, stock in (
        ("receptor", pgr.receptor), ("enhancer", locus.site), ("pair", pair), ("site", occupied),
    )),
    # Match CtBP1 contact at CDH1, 1 T unit capture and 2 T residence.
    core.CtBPContact(reader=core.ctbp1, free=free, bound=pair).named("lcor_ctbp1_contact"),
    PrFootprint(free=pgr.receptor, vacant=locus.site, bound=occupied, opened=ac.opened, closed=ac.closed),
    core.CtBPContact(reader=pair, free=occupied, bound=blocked).named("lcor_pr_contact"),
    PrOutput(productive=ac.productive, actb=tx.actb_available, aldh2=tx.aldh2_available,
             available=occupied, message=locus.message),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
