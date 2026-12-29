"""What the MITF-M-driven SIRT1 then does: deacetylate and repress p300.

R-HSA-9854916 is MITF-M-dependent SIRT1 gene expression. Its promoter
and message step is already in this cell: l07_mitf_sirt1 puts an MITF-M
dimer on the SIRT1 promoter and feeds the one inducible SIRT1 message of
l07_sirt1_expression, whose supply control then raises free nuclear
SIRT1. Rather than build that twice, this file deepens a distinct step
the same event's reference list points to, and gives the SIRT1 it makes
a target it did not have.

Measured. Bouras 2005 (PMID 15632193, J Biol Chem), one of the event's
references, reports that SIRT1 deacetylation and repression of p300
involves lysine residues 1020 and 1024 within cell cycle regulatory
domain 1. So the enzyme's product here is not a histone mark but a
coactivator that has been switched down, and this cell has a heavily
contested free p300 pool for it to act on.

Why this matters more than another histone substrate. Free p300 of
l07_auts2 is drawn by the AUTS2 complex, the CITED2:EP300 pair of
l07_cited2_ap2 and so the PITX2, TGFA, ESR1 and CGA elements, the
liganded glycerol kinase exchange of l07_fabp4_pparg_gk, and the K206
acetylation of the MITF-M dimer in l05_mitf. That last one closes a
loop: MITF-M needs CREBBP or EP300 to write its own sentinel mark, and
MITF-M is what drives the SIRT1 message in l07_mitf_sirt1, so SIRT1
repressing p300 is negative feedback on the coactivator its own
inducer depends on. Nothing asserts the sign of that loop here; it
follows from the shared pool.

Model. Treat the existing free p300 as the CRD1-acetylated, competent
form, which is what every component that uses it already assumes, and
add one repressed form beside it. SIRT1 erases the mark with one NAD+
per site, returning nicotinamide and O-acetyl-ADP-ribose and keeping
the enzyme, by reusing the H4K16Turnover component of l07_sirt1
unchanged: same 0.5/(U**2 T) activity, same cofactor accounting, same
retained catalyst, so the two SIRT1 substrates are compared on one
form. Its field named available holds the deacetylated product, which
here is the repressed coactivator rather than a free histone.

The return route is the assumed part. A mark that is erased must be
rewritten or p300 drains away, and the documented candidate is p300
autoacetylation, so the repressed form reacetylates itself with one
nuclear acetyl-CoA, releasing one CoA. That the autoacetylation
restores K1020 and K1024 specifically is not established by the source,
which addresses the erasure only, and the 0.3/(U T) rate is borrowed
from the CREBBP transfer rate used for the MITF K206 mark in l05_mitf
and for BMAL1 K538 in l07_clockac. Both are replaceable, and they set
how deep the repression can go at a given SIRT1 level; with no return
step at all the pool would empty irreversibly, which no source
supports. The donor is the shared nuclear acetyl-CoA pool of l07_k18,
whose key still says k18 but which l05_mitf and l07_clockac already use
as the common nuclear donor, with its one sharing policy there.

Not modelled, and unknown rather than zero. CREBBP is a separate pool
in runs.acetylation and is not given a CRD1 state, although it carries
a homologous domain, so this change biases the MITF-M writer choice
toward CREBBP whenever SIRT1 is high. SUMOylation of CRD1, which the
domain is known for, is not resolved. Neither is any effect of the
repressed form other than being unavailable, so it is counted in the
p300 balance and does nothing else.

What another component sees. Free SIRT1, whose supply l07_mitf_sirt1
and l07_clockac drive, now spends NAD+ on this substrate as well as on
H4K16 and the BMAL1 K538 reset, so the three compete for one cofactor
pool and for the enzyme. Each repressed p300 is one withdrawn from
AUTS2 recruitment, the CITED2 pair and its four promoters, the
glycerol kinase exchange and MITF-M K206 writing. Compare matched
MITF-M and CLOCK input across free NAD+, and follow repressed and free
p300, the CITED2-dependent elements, MITF-M acetylation and the
nicotinamide and O-acetyl-ADP-ribose the erasures release. Implemented
and parsed only, not run.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions import l07_sirt1 as s
from runs.contributions.l07_auts2 import p300
from runs.contributions.l07_k18 import coa, donor
from runs.nuclear_inventory import cell, nucleus


class Crd1Deacetylation(s.H4K16Turnover):
    source = (
        "PMID 15632193: SIRT1 deacetylation and repression of p300 "
        "involves K1020 and K1024 in CRD1. Keep the l07_sirt1 activity "
        "of 0.5/(U**2 T), one NAD+ per site, nicotinamide and "
        "O-acetyl-ADP-ribose returned and the enzyme retained, so the "
        "histone and coactivator substrates share one form. No rate for "
        "this substrate was found."
    )


class Crd1Autoacetylation(Component):
    source = (
        "Assumed return route. The erased mark must be rewritten or the "
        "pool drains; p300 autoacetylation is the documented candidate, "
        "though the source addresses erasure only and does not place "
        "autoacetylation on K1020 or K1024. One nuclear acetyl-CoA per "
        "mark, one CoA released. Borrow the 0.3/(U T) CREBBP transfer "
        "rate used for MITF K206 in l05_mitf and BMAL1 K538 in "
        "l07_clockac. Replaceable, and it sets the depth of repression."
    )
    repressed: Stock = reads_amount(U)
    competent: Stock = reads_amount(U)
    acetyl: Stock = reads_amount(U)
    released: Stock = reads_amount(U)
    activity = parameter(0.3 / (U * T), nonnegative=True)
    rewrite = cycle(
        rate=activity * repressed * acetyl,
        per_cycle=[move(1, repressed, competent), spend(1, acetyl), form(1, released)],
        publish_extent=True,
    )


repressed = cell.stock(nucleus, "ep300_crd1_deacetylated", U)
# Free p300 keeps its one sharing policy in l07_auts2, free SIRT1 and
# the H4 NAD+ pool theirs with their owners, and the nuclear acetyl-CoA
# donor its own in l07_k18. The repressed form is drawn only by the
# rewrite below. SIRT1 is read and retained, not consumed, and gets no
# synthesis or loss here: both stay in l07_clockac.
parts: tuple[Component, ...] = (
    Crd1Deacetylation(enzyme=s.sirt1, modified=p300, available=repressed, cofactor=s.nad,
                      released=s.nicotinamide,
                      acetyl_product=s.acetyl_adpr).named("l07_sirt1_ep300_crd1"),
    Crd1Autoacetylation(repressed=repressed, competent=p300, acetyl=donor,
                        released=coa).named("l07_ep300_crd1_autoacetylation"),
)
# No repressed coactivator at the start.
start: dict[Stock, Quantity] = {repressed: 0 * U}
