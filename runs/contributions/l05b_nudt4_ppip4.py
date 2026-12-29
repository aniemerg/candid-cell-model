"""R-HSA-1855166. The second diphosphoinositol polyphosphate
phosphohydrolase on one substrate: NUDT4 takes PP-InsP4 to InsP5, where
NUDT3 already does.

Both halves exist here and were unconnected. l11_nudt3 owns the cytosolic
PP-InsP4 pool, the InsP5 product pool and the DIPP1 reaction between
them. l10_nudt4 owns the NUDT4 enzyme, with its one supply and one loss,
and uses it on 5-InsP7, saying in its own words that it excludes the
PP-InsP4 cohort. That exclusion is the reaction claimed here, so it is
added with the enzyme that was already standing there, and no second
enzyme pool is declared.

Which enzyme and which form. NUDT4 (Q9NZJ9), the DIPP2 isoform, as a
magnesium-loaded hydrolase; the event's references (PMID 11502751 and
PMID 10827188) cover the DIPP family's activity on diphosphoinositol
polyphosphates. Both isoforms remove the beta phosphate of the
diphosphate group, so the molecular change is the same one l11_nudt3
counts: six phosphates in, five in the product and one free. What
distinguishes the changed form is where it can go next, below.

What the changed form does that the substrate cannot. PP-InsP4 is a
diphosphate, a donor-competent form; InsP5 is not, and in this cell it
is a competing substrate for IP6K1. In l10_nudt4 the InsP5 pool sits in
the denominator of the InsP6 to 5-InsP7 kinase step at a measured Km of
1.2 micromolar, and l10_ip6k1_ip5 carries the InsP5 kinase reaction
itself. So every turnover here both removes a pyrophosphate and adds to
the pool that slows InsP6 pyrophosphorylation and feeds its own kinase
route. The phosphate released joins the shared cytosolic pool l10_nak
owns, which GAPDH and the pumps draw on.

Which free partner becomes limiting. The substrate, and now visibly so:
DIPP1 in l11_nudt3 and this DIPP2 reaction draw on the one PP-InsP4
pool, which is why that pool now carries an allocation policy in its
owner's file. The competing reaction that sees the change is the DIPP1
hydrolysis itself, which gets less substrate as soon as NUDT4 is
present. NUDT4 is also contested, in the other direction: the same
enzyme pool serves the 5-InsP7 hydrolysis in l10_nudt4, and because the
enzyme is read rather than occupied in both reactions, that competition
is not represented here; the two activities add instead of dividing one
enzyme between them. That is the approximation to fix if the enzyme
becomes scarce.

Assumed. The rates, by reuse: the DIPP1 component is reused unchanged,
so this branch takes its 1 U/T capacity at unit enzyme and its half
response at half a unit of substrate, and no isoform difference is
asserted. The sources for either isoform give no turnover number in
these units, and the relative efficiency of DIPP1 and DIPP2 on PP-InsP4
is not transplanted from the 5-InsP7 data. Magnesium, water and protons
buffered, as in both parent modules.

Implemented and parse-checked only. Not exercised in a run.
"""

from cellmodel import Component, Quantity, Stock
from runs.contributions.l10_nak import phosphate_c
from runs.contributions.l10_nudt4 import nudt4
from runs.contributions.l11_nudt3 import Dipp1, product, substrate


class Dipp2(Dipp1):
    source = (
        "R-HSA-1855166 with PMID 11502751 and PMID 10827188 for the DIPP "
        "family acting on diphosphoinositol polyphosphates: NUDT4, the "
        "DIPP2 isoform (Q9NZJ9), hydrolyzes PP-InsP4 to InsP5 and "
        "phosphate. The DIPP1 component of l11_nudt3 is reused unchanged, "
        "including its 1 U/T capacity at unit enzyme, its half response "
        "at half a unit pulse, its pooling of positional isomers and its "
        "phosphate accounting, six in and five plus one out. Assumed: "
        "that those borrowed values apply to this isoform, since neither "
        "source gives a turnover number in these units and the 5-InsP7 "
        "kinetics are deliberately not transplanted. The enzyme is read "
        "and retained, as in both parent modules. Magnesium, water and "
        "protons buffered."
    )


# Nothing new is declared. The enzyme keeps its owner (l10_nudt4, which
# holds its one supply and one loss), the substrate and product pools
# l11_nudt3, whose file now carries the one policy for the two components
# drawing on the substrate, and the phosphate l10_nak.
parts: tuple[Component, ...] = (
    Dipp2(enzyme=nudt4, substrate=substrate, product=product, phosphate=phosphate_c,
          ).named("l05b_nudt4_ppip4_hydrolysis"),
)
# Pulse PP-InsP4 and compare NUDT4 present or absent at matched NUDT3:
# the substrate is then divided between the two hydrolases, more InsP5
# appears, and the InsP6 to 5-InsP7 step in l10_nudt4 slows through the
# measured InsP5 competition. Illustrative, since this isoform's rate is
# borrowed from the other.
start: dict[Stock, Quantity] = {}
