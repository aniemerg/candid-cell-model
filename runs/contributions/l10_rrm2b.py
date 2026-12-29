"""R-HSA-8866405. The p53-inducible small subunit makes a second RNR form.

R-HSA-111742 put the glutaredoxin branch on the ordinary M1M2 enzyme
(l10_rnr_cdp_glrx). This is the same chemistry on M1M2B, where RRM2B
replaces RRM2 beside the catalytic RRM1. The form is the point, and what
limits it is upstream of the chemistry: RRM2B is induced in a
p53-dependent way, so this module runs the induction rather than assuming
the subunit.

The route: competent p53 occupies an RRM2B promoter site, an occupied
site transcribes several times faster than a vacant one, the message sets
the effective RRM2B supply, and free RRM2B pairs with a unit of the
shared cytosolic RNR activity to give M1M2B, which reduces CDP on
glutathione. Without competent p53 the site stays vacant, basal message
holds the basal supply, and the M1M2B cohort stays small; a p53 cohort
raises it.

What another component sees: M1M2B takes its RRM1 share out of the same
pool the specificity-switching modules draw on (l02_rrm1, l10_rnr_udp,
l05_rnr_gdp), so p53 induction moves reducing capacity from the
effector-switched states into a form that is not effector-switched, and
it competes with the M1M2 glutaredoxin branch for CDP and for
glutathione, hence for the NADPH that GSR (l06_gsr) spends. The dCDP
goes to CMPK1 (l10_cmpk1).

Implemented and parse-checked only. Not run.
"""
from cellmodel import (
    Component, Flow, Quantity, Stock, T, U, control, cycle, external, flow, form, move,
    parameter, reads_amount, reads_flow, spend,
)
from runs import accessibility as ac
from runs.contributions import l07_jup as sf, translation as tr
from runs.contributions.l02_glrx_nak import glrx
from runs.contributions.l05_txnrd1 import rnr
from runs.contributions.l06_cth import gsh
from runs.contributions.l06_gsr import gssg
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_cmpk1 import dcdp
from runs.contributions.l10_rnr_cdp_glrx import GlutaredoxinCoupledReduction
from runs.contributions.l10_srd5a3 import cdp
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation, synthesis


class Rrm2bInduction(Component):
    source = (
        "Measured, in direction: UniProt Q7LG56 INDUCTION, 'Induced by "
        "ultraviolet and g-irradiation and adriamycin treatment in a "
        "wild-type p53-dependent manner'. Tanaka et al. 2000 Nature 404:42 "
        "(PMID 10716435) identified this ribonucleotide reductase gene in a "
        "p53-dependent checkpoint for DNA damage. "
        "Borrowed: the promoter and message arithmetic of l04_arg1_tp53, "
        "including its calibration, 0.001 U of sites with 12.5/T output "
        "holding 0.05 U of functional message against the 0.25/T shortening "
        "in runs.contributions.translation, and its accessibility gate "
        "through the shared p53 binding of l07_jup. The damage input itself "
        "is not modeled: competent p53 is supplied there and starts empty, "
        "so this is the switch and an unirradiated cell sits at basal. "
        "Assumed: a threefold transcription rate on an occupied site "
        "against a vacant one. The sign of the regulation is measured, the "
        "fold is a placeholder, and no induction kinetics are transferred "
        "from the cited work. This reverses the sign of the ARG1 template, "
        "which halves output on occupancy."
    )
    vacant: Stock = reads_amount(U)
    occupied: Stock = reads_amount(U)
    message: Stock = reads_amount(U)
    supply: Flow = reads_flow(U / T)
    output = parameter(12.5 / T, nonnegative=True)
    induction = parameter(3, nonnegative=True)
    express = flow(source=external("implicit_nucleotides"), target=message,
                   rate=output * (vacant + induction * occupied), publish_total=True)
    translate = control(target=supply, replace=supply.baseline * message / (0.05 * U))


class HoloenzymePairing(Component):
    source = (
        "Measured: UniProt Q7LG56 SUBUNIT and FUNCTION, 'Part of the "
        "ribonucleotide reductase (RNR) complex that is composed of a "
        "catalytic large alpha subunit (RRM1/RR1) and a small beta subunit "
        "RRM2B/RR2B', the active form being an alpha2beta2 heterotetramer "
        "in which the RRM2B subunits provide the diferric-tyrosyl radical "
        "cofactor. Reactome names the catalyst of R-HSA-8866405 as RNR "
        "(M1M2B), distinct from the M1M2 form of R-HSA-111742. "
        "Assumed: the collapsed stoichiometry and both rate constants. This "
        "cell tracks assembled cytosolic RNR as activity equivalents rather "
        "than subunits, as l02_rrm1 states, so one unit of RRM2B converts "
        "one unit of those equivalents into one unit of M1M2B and releases "
        "it again on separation. What that absorbs: the alpha2beta2 count, "
        "and the RRM2 subunit RRM2B displaces, which has no stock here, so "
        "nothing is returned for it. Totals over the shared pool and the "
        "M1M2B form are still conserved apart from the losses below. Take "
        "0.5/(U T) pairing and 0.1/T separation, the placeholder pair also "
        "used in l10_mgll and l10_nme3_hexamer; no Kd for the RRM1-RRM2B "
        "pair is transferred. The dATP-dependent AHCYL1 complex that "
        "UniProt also records for RRM2B is not represented."
    )
    free: Stock = reads_amount(U)
    pool: Stock = reads_amount(U)
    holo: Stock = reads_amount(U)
    pairing = parameter(0.5 / (U * T), nonnegative=True)
    separation = parameter(0.1 / T, nonnegative=True)
    associate = cycle(
        rate=pairing * free * pool,
        per_cycle=[spend(1, free), move(1, pool, holo)], publish_extent=True,
    )
    separate = cycle(
        rate=separation * holo,
        per_cycle=[move(1, holo, pool), form(1, free)], publish_extent=True,
    )


class M1M2BReduction(GlutaredoxinCoupledReduction):
    source = (
        "Measured: Reactome R-HSA-8866405, 'RNR (M1M2B) reduces nucleotide "
        "diphosphates to deoxynucleotide diphosphates (glutaredoxin)', the "
        "M1M2B counterpart of R-HSA-111742, with the same four references "
        "and the same cytosolic localization established by Pontarin et al. "
        "2008 Proc Natl Acad Sci USA 105:17801 (PMID 18997010). "
        "Borrowed: the whole rate law, coefficient, glutaredoxin midpoint "
        "and glutathione stoichiometry from l10_rnr_cdp_glrx, which this "
        "subclasses, and the CDP substrate, so the two holoenzyme forms "
        "differ here only in which site pool drives them and can be "
        "compared directly on one reaction. "
        "Assumed: that equality. The M1M2B holoenzyme is reported to be "
        "less active than M1M2 in the literature this cell has not "
        "transferred, and no kcat or Km ratio between the forms is used "
        "here, so an equal coefficient is a placeholder and not a claim "
        "that the two forms are equally fast. M1M2B is also not subject to "
        "the ATP, dATP and dGTP specificity switching the M1M2 pools carry "
        "in this cell: that regulation is not represented for this form "
        "rather than asserted to be absent."
    )


vacant = cell.stock(nucleus, "rrm2b_vacant", U)
bound = cell.stock(nucleus, "rrm2b_tp53", U)
message = cell.stock(cytosol, "rrm2b_mrna", U)
inactive = cell.stock(cytosol, "rrm2b_inactive_mrna", U)
free = cell.stock(cytosol, "free_rrm2b", U)
holo = cell.stock(cytosol, "rnr_m1m2b", U)
supply = synthesis(free, 0.01 * U / T, source=(
    "Assumed: basal effective supply of 0.01 U/T, balancing 0.1 U of free RRM2B "
    "at the 0.1/T loss below, chosen to match the small ADP-selective RNR pool "
    "l05_txnrd1 supplies. Lumps RRM2B translation and maturation, which this "
    "cell does not model; the Rrm2bInduction control above replaces this rate "
    "in proportion to the message, so this value is the basal point of that "
    "scaling, not a fixed supply. Replace with a Translation when RRM2B mRNA "
    "is translated explicitly."
))
# One policy per contested pool, here where both are declared: free RRM2B is
# drawn on by pairing and by its own loss, and the holoenzyme by separation and
# by its own loss. The pools read from elsewhere already have one each: the
# shared RNR equivalents in l02_rrm1, CDP in l10_ndpk_cdp, glutathione in
# l06_oplah, and competent p53 in l09_rnf38. GSSG and dCDP are only formed.
parts: tuple[Component, ...] = (
    sf.SFNBinding(free=sf.p53, vacant=vacant, bound=bound,
                  opened=ac.opened, closed=ac.closed).named("l10_rrm2b_p53_binding"),
    Rrm2bInduction(vacant=vacant, occupied=bound, message=message, supply=supply.produce),
    tr.MessageDecay(message=message, inactive=inactive).named("l10_rrm2b_decay"),
    supply,
    HoloenzymePairing(free=free, pool=rnr, holo=holo).named("l10_rrm2b_m1m2b_pairing"),
    M1M2BReduction(pyrimidine=holo, mediator=glrx, substrate=cdp, product=dcdp,
                   thiol=gsh, disulfide=gssg).named("l10_m1m2b_cdp_glutaredoxin"),
    Access(pool=free).named("l10_free_rrm2b_access"),
    Access(pool=holo).named("l10_rnr_m1m2b_access"),
    degradation(free, 0.1 / T, source=(
        "Assumed: 10 T mean lifetime for the free subunit, the active lifetime "
        "l05_txnrd1 and l10_rnr_udp use for RNR cohorts."
    )),
    degradation(holo, 0.1 / T, source=(
        "Assumed: the same 10 T lifetime for the holoenzyme, matching the "
        "selective site pools of l10_rnr_udp and l05_rnr_gdp, which are also "
        "supplied only by switching. One unit lost here retires the RRM1 share "
        "with the RRM2B share and does not return it to the shared pool, so a "
        "standing M1M2B cohort is a net draw on RNR equivalents, which only "
        "l05_txnrd1 replaces."
    )),
)
start: dict[Stock, Quantity] = {
    vacant: 0.001 * U, bound: 0 * U, message: 0.05 * U, inactive: 0 * U,
    free: 0.1 * U, holo: 0 * U,
}
