"""Carrier-dependent nuclear entry for the GLI3 activator in the Hedgehog
'on' state.

R-HSA-5635843 (Reactome human release 99, Hedgehog 'on' state) is a
BlackBoxEvent with GLI1 (P08151) and GLI3 (P10071) as input/output: GLI
translocates to the nucleus. Its own references PMID 20956384, 20154143,
19996169 and 16611981 are taken from the packet as data.

Both translocations are present in this cell, so this module deepens one
step rather than adding a route. GLI1 shuttles in l07_gli1_sufu with
transport factors buffered. GLI3 reached the nucleus by one lumped 1 T
flow in l12_stk36 that stood for ciliary exit and nuclear import together.
That flow now ends in a cytosolic phospho-GLI3 pool, and the import is
resolved here on the classical carriers the cell already runs: free KPNA1
and KPNB1 load the cargo in the cytosol and nuclear Ran-GTP releases it,
exactly as RB1 arrives in l11_rb1_import and KEAP1 in l08_kpna6.

  PMID 16293631 (Sheng, Chi, Zhang, Xie, J Biol Chem 2006 281:9-12):
  GLI1 carries a nuclear localization signal whose neighbouring PKA site
  sets its nuclear localization, so GLI nuclear accumulation is a signal-
  dependent, signal-bearing import rather than free diffusion.
  PMID 18559511 (Krauss, Foerster, Schneider, Schweiger, Cancer Res 2008
  68:4658-4665): the nuclear localization and activity of GLI3 are
  separately regulated, which is what makes import worth resolving for
  GLI3 and not only GLI1. The classical alpha/beta pathway itself rests on
  the references l08_kpna1 already carries (PMID 7892216, review
  PMID 18657223).

What changes and what another component sees. Cytosolic phospho-GLI3 falls
while nuclear phospho-GLI3 rises. The carrier is taken and returned: one
free KPNA1 and one KPNB1 leave the cytosol per molecule, and on arrival the
receptor leaves as nuclear KPNB1-Ran-GTP and one free nuclear KPNA1 appears.
Those are the same pools RB1, KEAP1, UTP3 and the ribosomal protein routes
use, and free nuclear KPNA1 is read by NUP50 in l08_nup50, so GLI3 entry
and those arrivals now compete for carriers and for nuclear Ran-GTP instead
of bypassing them.

What uses the delivered cargo. Nuclear phospho-GLI3 is already the
substrate SETD7 methylates (l12_setd7_gli3), the partner CREBBP captures
(l12_stk36, runs.acetylation), and through either the methylated or the
unmethylated complex it occupies the GLI1 promoter of l01_gli3 and raises
GLI1 message, which l07_gli1_sufu translates. So the arrival changes a
downstream transcript, not only a compartment total.

Condition and consequence. The route runs only in the 'on' state, when
active STK36 has marked ciliary GLI3, and only with a KPNA1 cohort. This is
the one change other contributors see: free KPNA1 starts at 0 U in l08_kpna1
with no supply, so an illustrative run of l12_setd7_gli3 or l12_stk36 must
now pulse KPNA1 together with the Hedgehog input. Nothing in the default
cell moves, since ciliary GLI3, active STK36 and KPNA1 all start at 0.

Counts. The adapter complex holds one KPNA1 and one phospho-GLI3; the
loaded complex adds one KPNB1. Both count in the carrier and the GLI3
balances, as l08_kpna6 counts its own. The GLI3 phosphate from l12_stk36 is
retained throughout. One nuclear Ran-GTP is spent per arrival and becomes
nuclear KPNB1-Ran-GTP, with release factors permissive and receptor
recycling left to the separate CSE1L and RanBP routes.

Values. Measured: none of these steps has a GLI3 rate constant; the cited
work is qualitative on localization. Borrowed: 1/(U T) adapter binding,
receptor recruitment and Ran-dependent passage from l08_kpna6, itself
borrowed from the KPNA1 scale in l08_kpna1. Assumed: KPNA1 is an
illustrative classical adapter with no isoform specificity assigned, the
same choice l11_rb1_import records; one adapter and one receptor per
phospho-GLI3, with the GLI NLS taken as exposed once STK36 has marked it,
which is the licensing assumption l12_stk36 already states; GLI3 import is
treated as classical alpha/beta by analogy with the conserved basic GLI
NLS, since no GLI3 import receptor is identified in the sources; the GLI1
arm of the event is left where it is, as a buffered shuttle in
l07_gli1_sufu, so no second GLI1 entry route is created here.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l08_kpna1 import alpha, target, nuclear as kpna1_inside, ran_gtp, complexed
from runs.contributions.l08_kpna6 import KeapImport
from runs.contributions.l12_stk36 import exited, nuclear as nuclear_gli3
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class Gli3Entry(KeapImport):
    source = (
        "PMID 16293631 and PMID 18559511 for signal-bearing, regulated GLI "
        "nuclear localization, with the classical pathway as in l08_kpna1. "
        "Keep the l08_kpna6 assumptions: adapter binding before receptor "
        "recruitment, 1 T at unit partners for binding and passage, "
        "negligible losses, adapter return only through CSE1L. Carry the "
        "STK36-marked activator, which is the form licensed for entry."
    )


pair, loaded = (cell.stock(cytosol, name, U) for name in (
    "kpna1_phospho_gli3", "kpnb1_kpna1_phospho_gli3"))
parts: tuple[Component, ...] = (
    Gli3Entry(adapter=alpha, cargo=exited, pair=pair, beta=target, loaded=loaded,
              ran=ran_gtp, complexed=complexed, inside=kpna1_inside,
              delivered=nuclear_gli3).named("l11_gli3_nuclear_entry"),
)
start: dict[Stock, Quantity] = {pair: 0 * U, loaded: 0 * U}
