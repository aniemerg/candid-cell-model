"""Q06889 EGR3 on the shared NAB2 element, the third and last arm of
R-HSA-9612483. The supported cofactor in this record's own
measurement is NAB2 itself: EGR3 induces it and NAB2 represses EGR3
back.

What was here. l07_nab2 owns the responsive NAB2 site cohort, with
mobile EGR1 occupying it, the occupied site templating NAB2 message
and free NAB2 masking the factor on the site; l07_egr2_nab2 added
EGR2 on the same element and noted that the Reactome event names
EGR1, EGR2 and EGR3 together, leaving the EGR3 arm out. This adds it,
on the same site, with the same classes and rates.

Measured, and what it changes. Kumbrink 2010 (PMID 20506119, melanoma
and carcinoma cells), the paper l07_egr2_nab2 rests on, reports that
EGR1, EGR2 and EGR3 each induce NAB2 through similar cis-regulatory
elements; that EGR1 and EGR3 are the more potent activators and act
in concert, while EGR2 is weaker; that NAB2 represses activation by
each of them; and that siRNA against EGR3 lowered endogenous NAB2 and
EGR2 as well. So EGR3 takes the full EGR1 transcription weight here,
not the half weight l07_egr2_nab2 assigns EGR2 — that is a measured
ordering, not an assumption, though the ratio itself is not reported
and the two weights stay replaceable. Swirnoff 1998 (PMID 9418898)
has the Nab corepressors repressing three NGFI-A family members
including Egr3, and reports that Nab1 blocks neither DNA binding nor
nuclear localisation, which is why the mask keeps EGR3 on the site
instead of removing it.

Nuclear EGR3 is supplied here, off by default: no Translation makes
it, and the entry's own leads (muscle spindle development, sprouting
angiogenesis) are tissue outcomes this cell does not follow. The
site, the EGR1-occupied cohort, free NAB2 and the message keep their
owners. Each EGR arm competes for one vacant site cohort, so adding
EGR3 lowers EGR1 and EGR2 occupancy at fixed site supply.
Implemented and parse-checked only. Not exercised in a run.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs import accessibility as ac
from runs.contributions import l07_nab2 as n2, transcription as tx
from runs.contributions.l07_egr2_nab2 import Egr2Nab2Mask, Egr2Nab2Output, Egr2Nab2Site
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation, synthesis


class Egr3Nab2Site(Egr2Nab2Site):
    source = (
        "PMID 20506119: the three EGR factors work through similar "
        "cis-regulatory elements at this promoter, so one site takes "
        "one factor. The l07_egr2_nab2 rates unchanged, 1/(U T) "
        "accessible encounter and 2 T residence."
    )


class Egr3Nab2Mask(Egr2Nab2Mask):
    source = (
        "PMID 9418898 names Egr3 among the family members the Nab "
        "corepressors repress, and PMID 20506119 confirms NAB2 "
        "represses EGR3-driven activity. Same 1/(U T) and 2 T "
        "residence as the EGR1 and EGR2 masks, factor left on the site."
    )


# Owned here: nuclear EGR3 and its two site states. The vacant site
# cohort, the EGR1 states, free NAB2 and the NAB2 message keep their
# owners in l07_nab2, which carries the site's one policy. EGR3 and the
# occupied state each have two spenders, so each carries a policy.
free = cell.stock(nucleus, "nuclear_egr3", U)
occupied, masked = states = tuple(cell.stock(nucleus, key, U) for key in (
    "nab2_egr3", "nab2_egr3_feedback",
))
parts: tuple[Component, ...] = (
    RemodelerAccess(pool=free).named("l01_nuclear_egr3_access"),
    RemodelerAccess(pool=occupied).named("l01_nab2_egr3_access"),
    Egr3Nab2Site(free=free, vacant=n2.site, bound=occupied, opened=ac.opened,
                 closed=ac.closed).named("l01_nab2_egr3_binding"),
    # relative=1: the measured ordering puts EGR3 with EGR1, above EGR2's half weight.
    Egr2Nab2Output(productive=ac.productive, actb=tx.actb_available,
                   aldh2=tx.aldh2_available, available=occupied, message=n2.message,
                   relative=1).named("l01_nab2_egr3_output"),
    Egr3Nab2Mask(repressor=n2.chain, exposed=occupied,
                 masked=masked).named("l01_nab2_egr3_feedback"),
    synthesis(free, 0 * U / T, source=(
        "Optional nuclear EGR3 pulse, off by default. No Translation makes it "
        "yet. The induced amount is unknown and not zero."
    )),
    degradation(free, 0.1 / T, source=(
        "Borrow the free nuclear factor lifetime of 10 T used for EGR2's pool. "
        "A factor masked on the site is protected."
    )),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (free, *states)}
