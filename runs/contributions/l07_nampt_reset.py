"""SIRT1 capture on fully marked NAMPT promoter equivalents.

R-HSA-9859928, PMID 25309798. Lump compatible E boxes into one site
class. Assume independent K9ac and K14ac fractions and a local K16ac
opportunity per 0.001 U site pulse. Reserve all three marks, K538ac
dimer and enzyme together. Free SIRT1 reset and CRY capture compete
before assembly. SIRT1 capture also ends the mark-dependent increment.

At fixed K538ac, compare full marks to missing local K16ac. Follow free
SIRT1, NAD draw and return to CLOCK-family supply. Count held and primed
as one promoter, one dimer, one SIRT1 and one each of K9, K14 and K16.
Abort restores all marks. Productive completion releases four NAM and
four acetyl-ADP-ribose per reset with no additional donor consumption.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions import l07_clock as c, l07_saga as k9, l07_tftc as k14, l07_sirt1 as s
from runs.contributions.l07_nampt_clock import held, modified, primed, site
from runs.contributions.l07_nampt_tails import local, local_ac
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.contributions.l07_per2_reset import LocusReset


class NamptCapture(Component):
    source = "R-HSA-9859928. Borrow PER2 1/(U T) capture at full marks and 2 T reversible dwell."
    enzyme: Stock = reads_amount(U)
    pair: Stock = reads_amount(U)
    ac9: Stock = reads_amount(U)
    ac14: Stock = reads_amount(U)
    ac16: Stock = reads_amount(U)
    complexed: Stock = reads_amount(U)
    capture = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    join = cycle(
        rate=capture * enzyme * pair * (ac9 / (4 * U)) * (ac14 / (4 * U)) * (ac16 / (0.001 * U)),
        per_cycle=[spend(1, enzyme), spend(1, pair), spend(1, ac9), spend(1, ac14),
                   spend(1, ac16), form(1, complexed)], publish_extent=True)
    abort = cycle(
        rate=release * complexed,
        per_cycle=[spend(1, complexed), form(1, enzyme), form(1, pair),
                   form(1, ac9), form(1, ac14), form(1, ac16)])


class NamptReset(LocusReset):
    source = "PMID 18662547. Borrow PER2 BMAL1-first 0.5/(U T) and three grouped tail reactions."


start: dict[Stock, Quantity] = {}
parts: tuple[Component, ...] = (
    NamptCapture(enzyme=s.sirt1, pair=modified, ac9=k9.k9_ac, ac14=k14.k14_ac,
                 ac16=local_ac, complexed=held),
    NamptReset(held=held, primed=primed, enzyme=s.sirt1, pair=c.clock_bmal1, site=site,
               free9=k9.k9_free, free14=k14.k14_free, free16=local,
               nad=s.nad, nam=s.nicotinamide, adpr=s.acetyl_adpr),
    RemodelerAccess(pool=local_ac).named("nampt_local_k16_access"),
    RemodelerAccess(pool=held).named("nampt_held_access"),
)
