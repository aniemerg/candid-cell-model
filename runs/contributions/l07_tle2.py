"""Q04725. Share TLE2 between HES1 feedback and TCF7L2 repression.

R-HSA-8944349 and PMID 19460168 support Groucho/TLE-mediated Wnt
repression. Borrow TLE1 tetramer architecture (PMID 24596249).
Human HES1 Q14469 reports weaker TLE2 than TLE1 interaction. Allow
one TLE2 tetramer on a self-bound HES1 dimer. Assume release of TLE
precedes site clearance, prolonging the already silent state without
a second repression multiplier. This kinetic effect is hypothetical.

At equal TLE2 vary HES1 feedback occupancy and track TBL access and
MYC transcription in the paired enhancer scenario. Count four TLE2
chains in every tetramer. The HES state retains two HES1 and one
promoter. The Wnt state retains one TCF7L2 and one enhancer end.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l07_gmnc_pair import GmncDimer
from runs.contributions.l07_maml2 import blocked
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.contributions.l07_tle1 import TleContact, site
from runs.nuclear_inventory import cell, nucleus


class Tle2Assembly(GmncDimer):
    source = "Pair stable dimers at 1/(U T) and assume 2 T unbound tetramer residence."


class Tle2Contact(TleContact):
    source = "Use equal assumed 1/(U T) capture and 2 T dwell. Relative TLE1 affinity does not set these rates."


dimer, tetramer, hes, wnt = states = tuple(cell.stock(nucleus, key, U) for key in (
    "tle2_dimer", "tle2_tetramer", "hes1_feedback_tle2", "tbl_tcf7l2_tle2",
))
parts: tuple[Component, ...] = (
    Tle2Assembly(chain=dimer, pair=tetramer),
    Tle2Contact(reader=tetramer, free=blocked, bound=hes).named("tle2_hes1"),
    Tle2Contact(reader=tetramer, free=site, bound=wnt).named("tle2_tcf7l2"),
    RemodelerAccess(pool=tetramer).named("tle2_tetramer_access"),
    RemodelerAccess(pool=blocked).named("hes1_feedback_access"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
