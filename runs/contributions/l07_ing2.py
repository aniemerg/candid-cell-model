"""ING2 K195 SUMO1 licenses SIN3A capture at a TMEM71 promoter.

R-HSA-4086083, PMID 20676127. Count a promoter-competent ING2
fraction and one tagged protein per TMEM71 site. Assume the shared
SIN3A complex pool can exchange accessory proteins rapidly, without
requiring that FAM60A belongs to the measured assembly. No inferred
TMEM71 transcription rate or global ING2 requirement. Keep resident
HDAC activity local and unresolved. Release SIN3A before undocking.

At equal 0.001 U TMEM71 and FAM60A-eligible site pulses compare ING2
transfer on and off. Follow SIN3A remaining for bulk K27 erasure and
TOPORS conjugation. Count the recruited species toward both SIN3A and
TMEM71, and one SUMO1 on every tagged ING2 including occupied states.
Hold that tag over the short competition window.
"""
from cellmodel import Component, Quantity, Stock, U
from runs import accessibility as ac
from runs.contributions.l04_nkx28 import PromoterBinding
from runs.contributions.l07_dnmt1_sumo import DNMT1Conjugation
from runs.contributions.l07_hmgn3 import NucleosomeContact
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.contributions.l07_sin3a import complex_free
from runs.contributions.l09_arf import charged, free
from runs.nuclear_inventory import cell, nucleus


class Ing2Transfer(DNMT1Conjugation):
    source = "PMID 20676127. Effective UBC9 transfer at 1/(U T), E3 contribution implicit."


class Ing2Footprint(PromoterBinding):
    source = "PMID 20676127. Use common opening gate, 1/(U T) docking and 2 T dwell."


class Ing2Recruitment(NucleosomeContact):
    source = "PMID 20676127. Borrow SIN3A promoter capture 1/(U T) and release 0.5/T."


ing2, tagged, vacant, occupied, recruited = (
    cell.stock(nucleus, key, U) for key in (
        "available_ing2", "sumo1_ing2_k195", "tmem71_vacant",
        "tmem71_sumo1_ing2", "tmem71_sumo1_ing2_sin3a",
    )
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (ing2, tagged, vacant, occupied, recruited)}
parts: tuple[Component, ...] = (
    Ing2Transfer(loaded=charged, spent=free, reader=ing2, modified=tagged),
    Ing2Footprint(free=tagged, vacant=vacant, bound=occupied, opened=ac.opened, closed=ac.closed),
    Ing2Recruitment(reader=complex_free, free=occupied, bound=recruited),
    RemodelerAccess(pool=occupied).named("tmem71_ing2_access"),
)
