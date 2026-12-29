"""Translation delays the return of NAB2 to its own EGR1 footprint.

Q15742. PMID 16260776 supports EGR1-dependent NAB2 promoter activation
and feedback, PMID 8668170 supports repression of EGR1. Represent
one effective induced site, constitutive SP1 permissive, basal RNA
omitted. Assume masking retains EGR1 and protects it from MIDN until
release. Extend masking to the EP300 reporter as a competition
hypothesis only. Neither endogenous EP300 nor NAB1 supply changes.

Compare a responsive 0.001 U site cohort versus absent sites with
equal mobile EGR1 and MIDN. Track translation, reporter RNA and
proteasome capture. One EGR1 and site in either promoter complex,
one additional NAB2 in each masked state. Transcription and nuclear
arrival lump rapid RNA export and protein import, respectively.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs import accessibility as ac
from runs.contributions import l04_nab1 as n, transcription as tx, translation as tr
from runs.contributions.l04_mnt import MNTTemplate
from runs.contributions.l04_nkx28 import PromoterBinding
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.contributions.l09_midn import mobile
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation


class Nab2Mask(n.EGRMask):
    source = "PMID 8668170. Match NAB1 masking at 1/(U T) with 2 T mean residence."


class Nab2Output(MNTTemplate):
    source = "PMID 16260776. Borrow EP300 reporter allocation per exposed EGR1 site."


site, bound, masked, chain, reporter = nuclear = tuple(cell.stock(nucleus, "nab2_" + k, U) for k in (
    "site", "egr1", "feedback", "free", "reporter_held",
))
message, inactive, busy = cyt = tuple(cell.stock(cytosol, "nab2_" + k, U) for k in (
    "mrna", "inactive", "ribosomes",
))
start: dict[Stock, Quantity] = {s: 0 * U for s in (*nuclear, *cyt)}
parts: tuple[Component, ...] = (
    PromoterBinding(free=mobile, vacant=site, bound=bound, opened=ac.opened, closed=ac.closed).named("nab2_site"),
    Nab2Output(productive=ac.productive, actb=tx.actb_available, aldh2=tx.aldh2_available,
               available=bound, message=message),
    tr.MessageDecay(message=message, inactive=inactive).named("nab2_decay"),
    tr.Translation(message=message, free=tr.free, engaged=busy, product=chain).named("translate_nab2"),
    degradation(chain, 0.1 / T, source="Assume 10 T unbound lifetime."),
    Nab2Mask(repressor=chain, exposed=bound, masked=masked).named("nab2_feedback"),
    Nab2Mask(repressor=chain, exposed=n.exposed, masked=reporter).named("nab2_ep300_mask"),
    # The vacant site cohort is now requested by EGR1 here and by EGR2 in
    # l07_egr2_nab2, following PMID 20506119, which finds EGR1, EGR2 and EGR3
    # activating NAB2 through similar cis-regulatory elements. Its one
    # allocation policy belongs here, with its declaration and start.
    *(RemodelerAccess(pool=s).named(f"nab2_access_{i}") for i, s in enumerate((bound, chain, site))),
)
