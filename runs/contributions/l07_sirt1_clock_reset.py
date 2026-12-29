"""SIRT1 binding at its own marked clock promoter competes with NAMPT.

R-HSA-9961783 and PMID 18662547. Infer K16 as the resolved H4 position
for this branch from the bound form. Reassign 0.001 U from bulk K16
to the l07_clocktails tail alongside 0.001 U eligible SIRT1 promoter.
As at NAMPT, assume independent H3 marks and permit CRY competition.
No inference that the bound state changes SIRT1 protein production.

At matched NAMPT sites compare zero versus 0.001 U marked SIRT1 sites.
Follow NAMPT capture and free nuclear SIRT1. Held and primed each retain
one enzyme and CLOCK dimer, a promoter and three histone positions.
Track the four NAD equivalents spent per complete reset. Released K16
remains local while K9 and K14 return to shared pools.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions import l07_clock as c, l07_clockac as ca, l07_sirt1 as s
from runs.contributions import l07_saga as k9, l07_tftc as k14
from runs.contributions.l07_clocktails import tail, tail_ac
from runs.contributions.l07_nampt_reset import NamptCapture
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.contributions.l07_per2_reset import LocusReset
from runs.nuclear_inventory import cell, nucleus


class Sirt1Capture(NamptCapture):
    source = "R-HSA-9961783. Borrow NAMPT triple-mark capture and 2 T mean reversible dwell."


class Sirt1PromoterReset(LocusReset):
    source = "PMID 18662547. Borrow PER2 0.5/(U T) BMAL1-first and grouped histone reset."


held = cell.stock(nucleus, "sirt1_clock_ac3_sirt1_k538ac", U)
primed = cell.stock(nucleus, "sirt1_clock_ac3_sirt1", U)
start: dict[Stock, Quantity] = {held: 0 * U, primed: 0 * U}
parts: tuple[Component, ...] = (
    Sirt1Capture(enzyme=s.sirt1, pair=ca.modified, ac9=k9.k9_ac, ac14=k14.k14_ac,
                 ac16=tail_ac, complexed=held),
    Sirt1PromoterReset(held=held, primed=primed, enzyme=s.sirt1, pair=c.clock_bmal1, site=ca.site,
                       free9=k9.k9_free, free14=k14.k14_free, free16=tail,
                       nad=s.nad, nam=s.nicotinamide, adpr=s.acetyl_adpr),
    RemodelerAccess(pool=held).named("sirt1_clock_held_access"),
)
