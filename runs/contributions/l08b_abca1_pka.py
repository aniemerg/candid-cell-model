"""R-HSA-5682101. PKA marks ABCA1, and the marked form lipidates apoA-I.

The record's input is a palmitoylated ABCA1 tetramer and its output the
same tetramer carrying two phosphoserines per protomer, eight ATP going
to eight ADP across the four. PKA is the catalyst and the summary names
the sites: Ser-1042 and Ser-2054, in the nucleotide binding domains,
with the efflux activity regulated by their phosphorylation.

What the cell had. l09_abca1 owns one surface ABCA1 cohort, counted as
transporter equivalents rather than tetramers, with outward
phosphatidylcholine movement; l08_pltp_abca1 adds a PLTP-occupied form
with the same activity; and l04_apoa1_ppara lipidates lipid-poor apoA-I
on that cohort, phosphatidylcholine first and then surface cholesterol,
to make the nascent particle that l08_nascent_hdl enriches and l08_lcat
esterifies. None of them had a phosphorylation state, so the regulation
the record is about could not be expressed at all.

The molecular form. A second surface pool is declared here for the
marked transporter, drawn from the l09_abca1 cohort by PKA and returned
by a phosphatase. Per transporter equivalent the record's eight ATP per
tetramer is two, which is what the marking step spends, and the reset
releases the same two phosphates. The palmitoylation of the input form
and the two serines the record already has on it before PKA acts are not
represented: this cohort is not resolved into tetramers or acylation
states, so those earlier modifications are assumed present on all of it.
PKA itself is read and retained; it is the same l03_pkig pool that
marks AQP2 in l08_aqp2, so the two substrates compete for one kinase.

What distinguishes the changed form. Lipidation of apoA-I. The marked
cohort carries its own copy of the l04_apoa1_ppara lipidation with a
threefold higher transporter-dependent capture, so moving ABCA1 into the
marked state raises the rate at which lipid-poor apoA-I becomes the
phosphatidylcholine-primed particle, and through it the nascent HDL that
ABCG1 and ABCG4 enrich and LCAT esterifies. The second, sterol-adding
step of that class is set to zero rate on this copy: it does not depend
on the transporter and l04_apoa1_ppara owns it, so counting it twice
would double the sterol loading. Outward phosphatidylcholine movement is
also instantiated on the marked pool at the unchanged l09_abca1 rate, so
marking does not silently remove leaflet activity; no evidence for a
difference there is used.

Evidence by kind. Measured: PMID 12196520 (See et al. 2002, JBC)
identified Ser-1042 and Ser-2054 as the PKA sites and showed that
site-specific phosphorylation regulates ABCA1-mediated phospholipid
efflux to apoA-I, which is the downstream process used here. Borrowed:
the marking rate, 0.5/(U U T), is the 1/(U U T) per-transfer PKA scale
of l08_aqp2 pooled over the two marks, and the lipidation form and its
other constants come unchanged from l04_apoa1_ppara. Assumed: the
threefold capture on the marked form, an order of magnitude chosen so
the marked route dominates while the unmarked cohort keeps the minority
activity that the serine-to-alanine form retained, not a ratio taken
from their figures; and the 0.1/T phosphatase reset, the same assumed
rate used for uninserted p-S256 AQP2, since no rate for ABCA1
dephosphorylation is used. Unknown, not zero: which phosphatase acts,
whether the two sites are marked in order, and whether the PLTP-occupied
form of l08_pltp_abca1 can be marked; that form is left unmarked here.

What changes and who sees it. The unmarked cohort falls and the marked
one rises while PKA is present, and the reverse when it is not. The
unmarked pool is also what PLTP binds in l08_pltp_abca1 and what
l09_abca1 loses to surface turnover, so marking competes with both; its
allocation policy already sits in l09_abca1 and covers the new draw. The
lipid-poor apoA-I and the primed particle each gain a second draw and
had no policy, so one is added for each at its declaration in
l04_apoa1_ppara, and the inner phosphatidylcholine leaflet, which three
outward instances now spend, gets the policy its outer partner already
had, at its declaration in l05_atp8b2.

Compare nascent and cholesterol-rich HDL, primed apoA-I and inner
phosphatidylcholine at matched apoA-I supply as PKA varies, including
zero, and against the same PKA with AQP2 present to draw the kinase.
Count ABCA1 across the unmarked, marked and PLTP-occupied pools and two
phosphates per marked transporter. Implemented, not exercised.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l03_pkig import active as pka
from runs.contributions.l04_apoa1_ppara import NascentLipidation, acceptor, loaded, primed
from runs.contributions.l03_osbpl2 import surface
from runs.contributions.l05_atp8b2 import inner, outer
from runs.contributions.l09_abca1 import OutwardPC, active as abca1
from runs.contributions.l10_exchange import adp_c, atp_c
from runs.contributions.l10_nak import phosphate_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class PkaMarking(Component):
    source = (
        "R-HSA-5682101 with its eight ATP per tetramer read as two per "
        "transporter equivalent, the unit this cell counts ABCA1 in. "
        "PMID 12196520 for the sites and the catalyst. Borrow the "
        "1/(U U T) per-transfer PKA scale of l08_aqp2 and pool the two "
        "marks into one step at half of it. The 0.1/T reset is assumed, "
        "as no ABCA1 phosphatase or rate is identified. The kinase is "
        "read and retained; magnesium and protons are buffered."
    )
    kinase: Stock = reads_amount(U)
    unmarked: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    marking = parameter(0.5 / (U * U * T), nonnegative=True)
    reset = parameter(0.1 / T, nonnegative=True)
    phosphorylate = cycle(rate=marking * kinase * unmarked * donor,
                          per_cycle=[move(1, unmarked, marked), move(2, donor, spent)],
                          publish_extent=True)
    dephosphorylate = cycle(rate=reset * marked,
                            per_cycle=[move(1, marked, unmarked), form(2, pi)],
                            publish_extent=True)


class MarkedLipidation(NascentLipidation):
    source = (
        "PMID 12196520: the PKA sites regulate ABCA1-mediated "
        "phospholipid efflux to apoA-I, so the marked transporter "
        "carries the faster capture. Threefold over the l04_apoa1_ppara "
        "rate is assumed, leaving the unmarked cohort the minority "
        "activity the serine-to-alanine form retained; it is not their "
        "measured ratio. The sterol step is zero here because it does "
        "not depend on the transporter and l04_apoa1_ppara owns it."
    )
    capture = parameter(3 / (U * U * T), nonnegative=True)
    addition = parameter(0 / (U * T), nonnegative=True)


class MarkedOutwardPC(OutwardPC):
    source = (
        "Keep the l09_abca1 outward phosphatidylcholine rate on the "
        "marked cohort, one ATP per lipid. No measured difference "
        "between the marked and unmarked forms is used for this step, "
        "so marking moves the activity rather than changing it."
    )


# Declared here with its starting amount: the PKA-marked surface cohort,
# empty until PKA is supplied, which is a scenario choice and not a claim
# that none is marked at rest.
marked = cell.stock(cytosol, "surface_p2s_abca1", U)
parts: tuple[Component, ...] = (
    PkaMarking(kinase=pka, unmarked=abca1, marked=marked, donor=atp_c, spent=adp_c,
               pi=phosphate_c).named("l08b_abca1_pka_marking"),
    MarkedLipidation(acceptor=acceptor, primed=primed, loaded=loaded, pc=outer, sterol=surface,
                     transporter=marked).named("l08b_abca1_marked_lipidation"),
    MarkedOutwardPC(active=marked, inner=inner, outer=outer, atp=atp_c, adp=adp_c,
                    pi=phosphate_c).named("l08b_abca1_marked_outward_pc"),
)
start: dict[Stock, Quantity] = {marked: 0 * U}
