"""CK1 and GSK3 finish the GLI2 degron, and beta-TrCP sends it to the proteasome.

R-HSA-5610718 (CK1 phosphorylates p-GLI2) and R-HSA-5610730 (GSK3
phosphorylates p-GLI2), Reactome release 99, Degradation of GLI2 by the
proteasome, citing PMID 16611981 and PMID 17283082: after PKA primes the
SUFU-held factor, CK1 and GSK3 add the further serial marks that make the
beta-TrCP degron, and SUFU is in the complex throughout.

l09_pka_gli2 stops at the PKA-marked SUFU-GLI2 and nothing used it, while
l09_ck1_gli3 and l09_gsk3_gli3 run the same two steps for GLI3 and
l09_gli1_pka hands the marked GLI1 pair to SCF-beta-TrCP. Put the GLI2 chain
together from those three laws: CK1 alpha of l12_apc_axin adds four marks,
the GSK3 of l09_fbxo17 adds three, SCF-beta-TrCP of l09_btrc takes the
finished pair and tags it with one package, SUFU returns to the free pool of
l07_gli1_sufu, and the shared proteasome digests the factor.

So the PKA-marked form now has a fate, GLI2 competes with GLI1, GLI3 and the
other clients for the two kinases, the ligase and the proteasome, and less
GLI2 is left for the ciliary launch of l01_gli2_ift. The GLI2 cohort is
optional and starts at zero, so the default cell is unchanged.

No phosphatase is assigned to either intermediate, as in the GLI3 files, so
the marks persist until the chain ends; that overstates their lifetime.
Implemented, not exercised.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l07_gli1_sufu import sufu
from runs.contributions.l09_btrc import active as ligase, donor
from runs.contributions.l09_ck1_gli3 import CaseinKinaseGliThree
from runs.contributions.l09_erad import Delivery
from runs.contributions.l09_fbxo17 import client as gsk3b
from runs.contributions.l09_gli1_pka import MarkedGliRecognition
from runs.contributions.l09_gsk3_gli3 import GskGliThree
from runs.contributions.l09_pka_gli2 import marked as primed
from runs.contributions.l09_turnover import Access, Process, free
from runs.contributions.l10_exchange import adp_c, atp_c
from runs.contributions.l12_apc_axin import ck1
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class CaseinKinaseGliTwo(CaseinKinaseGliThree):
    source = (
        "R-HSA-5610718. Reuse the GLI3 law of l09_ck1_gli3 and its assumed "
        "0.25/(U² T) for four lumped transfers at unit kinase and ATP, with "
        "no difference between the two factors taken from the entries."
    )


class GskGliTwo(GskGliThree):
    source = (
        "R-HSA-5610730. Reuse the GLI3 law of l09_gsk3_gli3 and its assumed "
        "three lumped marks over 3 T at unit kinase, ATP and substrate."
    )


class GliTwoRecognition(MarkedGliRecognition):
    source = (
        "PMID 16611981 for beta-TrCP acting on the fully marked factor. "
        "Reuse the GLI1 law of l09_gli1_pka: 1/(U T) encounter and transfer, "
        "0.5/T escape, one precharged package, and SUFU released at tagging. "
        "The phosphates follow the tagged chain, as there."
    )


ck1_marked, degron, bound, tagged, busy, products = states = tuple(
    cell.stock(cytosol, name, U) for name in (
        "sufu_gli2_ck1_marked", "sufu_gli2_full_degron", "scf_btrc_sufu_gli2",
        "tagged_gli2", "proteasome_gli2", "gli2_peptide_equivalents",
    )
)
# The PKA-marked pair, both kinases, the ligase, the packages, free SUFU and
# the proteasome keep their declarations, starting amounts and policies with
# their owners.
parts: tuple[Component, ...] = (
    CaseinKinaseGliTwo(kinase=ck1, primed=primed, marked=ck1_marked, atp=atp_c,
                       adp=adp_c).named("l09_ck1_gli2_mark"),
    GskGliTwo(kinase=gsk3b, primed=ck1_marked, complete=degron, atp=atp_c,
              adp=adp_c).named("l09_gsk3_gli2_mark"),
    GliTwoRecognition(ligase=ligase, pair=degron, bound=bound, package=donor, tagged=tagged,
                      partner=sufu).named("l09_gli2_btrc"),
    Delivery(extracted=tagged, available=free, occupied=busy).named("l09_deliver_gli2"),
    Process(bound=busy, free=free, products=products).named("l09_process_gli2"),
    *(Access(pool=s).named("l09_" + label + "_access") for s, label in (
        (ck1_marked, "sufu_gli2_ck1_marked"), (degron, "sufu_gli2_full_degron"),
        (bound, "scf_btrc_sufu_gli2"), (tagged, "tagged_gli2"),
    )),
)
# Each state counts one GLI2 and, up to tagging, one SUFU, with four marks
# after CK1 and seven after GSK3 on top of the four PKA marks of l09_pka_gli2.
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
