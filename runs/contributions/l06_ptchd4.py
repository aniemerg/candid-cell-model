"""Q6ZW05 (PTCHD4, PTCH53). A p53-induced PTCH1 homolog that lowers
canonical hedgehog signaling through SMO. The partner recruited is
competent p53 at a PTCHD4 response element. Its transcript is
translated on shared ribosomes into membrane PTCHD4, and PTCHD4 moves
signaling-competent ciliary SMO back to the periciliary membrane.

At matched hedgehog input vary competent p53 and compare ciliary SMO,
PKA held on SMO, GPR161 export, GLI2 tip recruitment and GLI1 output,
with the p53 sets and ribosomes this induction draws on. Without p53
the element stays vacant and nothing here acts.

Supported: p53 responsiveness of the gene, and less canonical
hedgehog signaling by SMO when PTCHD4 is raised. Not shown: a direct
PTCHD4-SMO contact or the step it changes. The return flow is one
lumped reading of that antagonism, by analogy with PTCH1, and is the
replaceable part of this module.
Implemented and parse-checked only. Not exercised in a run.
"""
from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, reads_amount
from runs import accessibility as ac
from runs.contributions import l04_mnt, l07_jup as sf, transcription as tx, translation as tr
from runs.contributions.l04_nkx28 import PromoterBinding
from runs.contributions.l12_fbf1 import outside
from runs.contributions.l12_gpr161 import smo
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation


class ResponseElement(PromoterBinding):
    source = (
        "PMID 25296753 (Chung 2014, human cell lines and tumors) "
        "PTCH53/PTCHD4 is highly responsive to p53 and is lower in "
        "TP53 mutant lines. Element position and occupancy are not "
        "taken from it. Borrowed: the accessibility-gated 1/(U T) "
        "binding and 2 T residence of the promoter class, one "
        "competent p53 set per occupied element, as for SFN."
    )


class InducedTranscript(l04_mnt.MNTTemplate):
    source = (
        "Borrowed Pol II background allocation per occupied element. "
        "Assume rapid processing and export. Induced increment only, "
        "with no basal PTCHD4 expression assigned."
    )


class SmoAntagonism(Component):
    source = (
        "PMID 25296753 raised PTCH53 inhibits canonical hedgehog "
        "signaling by SMO. No contact, sterol transport or rate is "
        "measured. Assumed: PTCHD4 acts like PTCH1 on SMO residence, "
        "returning free ciliary SMO to the periciliary pool at "
        "1/(U T), the unit lateral escape scale of l12_fbf1 at 1 U "
        "PTCHD4. PTCHD4 is retained. PKA-bound SMO must release "
        "PKA first. No hedgehog ligand binding by PTCHD4 is assumed, "
        "so ligand does not relieve this brake."
    )
    brake: Stock = reads_amount(U)
    inside: Stock = reads_amount(U)
    outside: Stock = reads_amount(U)
    removal = parameter(1 / (U * T), nonnegative=True)
    withdraw = flow(source=inside, target=outside, rate=removal * brake * inside,
                    publish_total=True)


# Owned here: the response element, the message forms and membrane
# PTCHD4. Competent p53, ribosomes and both SMO pools keep their owners
# and their one policy each (free_p53_sets_access in l09_rnf38, the
# ciliary SMO share in l12_fbf1, periciliary_smo_access in l01_smo_entry).
site = cell.stock(nucleus, "ptchd4_p53_element", U)
occupied = cell.stock(nucleus, "ptchd4_p53_element_p53", U)
message, inactive, engaged, membrane = (
    cell.stock(cytosol, "ptchd4_" + label, U)
    for label in ("mrna", "inactive_mrna", "ribosomes", "membrane_protein")
)
parts: tuple[Component, ...] = (
    ResponseElement(free=sf.p53, vacant=site, bound=occupied, opened=ac.opened,
                    closed=ac.closed).named("l06_ptchd4_p53_binding"),
    InducedTranscript(productive=ac.productive, actb=tx.actb_available, aldh2=tx.aldh2_available,
                      available=occupied, message=message).named("l06_ptchd4_output"),
    tr.MessageDecay(message=message, inactive=inactive).named("l06_ptchd4_decay"),
    tr.Translation(message=message, free=tr.free, engaged=engaged,
                   product=membrane).named("l06_ptchd4_translation"),
    SmoAntagonism(brake=membrane, inside=smo, outside=outside).named("l06_ptchd4_smo_antagonism"),
    degradation(membrane, 0.05 / T, source=(
        "Assume 20 T membrane lifetime. Insertion and delivery are "
        "lumped into completed translation."
    )),
)
# Offer 0.001 U receptive elements, as for the other p53 targets.
start: dict[Stock, Quantity] = {
    site: 0.001 * U, occupied: 0 * U, message: 0 * U, inactive: 0 * U, engaged: 0 * U,
    membrane: 0 * U,
}
