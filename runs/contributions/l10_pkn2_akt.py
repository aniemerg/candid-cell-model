"""PDPK1-activated PKN2 completes AKT1 activation at Thr308 without PIP3.

Reactome R-HSA-9860759, endothelial cell under laminar shear, with
its preceding event, PDPK1 phosphorylation of PKN2 at Thr816. PKN2
is Q16513. PMID 34499618, human endothelial cells: PKN2 is activated
by flow through Piezo1 and Gq/G11, and by calcium and PDK1. Its
suppression removed AKT1 Thr308 phosphorylation, PI3K activity was
not needed, and the route acted together with mTORC2 marking of
Ser473. PMID 10753910: PDK1 phosphorylates the activation loop of
PRK1/2, and the complex persists after PI3K inhibition.

The event title says serine-308 and lists a tyrosine kinase
activity. The site is Thr308 of P31749 and PKN2 is a serine and
threonine kinase.

Enzyme and form. Active PKN2 carrying the Thr816 mark acts on
Ser473-marked AKT1, the primed pool of l05_ins_eif4b, and gives the
doubly marked active AKT1 of l04_brf1_akt. The PDPK1 step in
l05_ins_eif4b needs PIP3. This one does not, so it is what completes
AKT1 when calcium rises and PI3K lipid is low.

What distinguishes the changed form. Active AKT1 joins the
HSP90-bound eNOS dimer and marks Ser1177 (l10_nos3_s1177), raising
NO output. It also feeds BRF1, eIF4B and its other clients. Primed
AKT1 is drawn away from CPPED1 reset.

Resting PKN2 is the optional unmarked cohort of l01_pkn2_cdk10,
absent by default and supplied without turnover. CDK10 marking of
Thr121/Thr124 and this Thr816 mark draw on the same pool. Whether
the CDK10-marked form also carries Thr816 is unresolved, so it is
left out of this route. With mTORC2-primed AKT1 and no PIP3, supply
0.5 U PKN2 and PDPK1 and compare active AKT1 and NO at low and
raised calcium. PKN2 is unmarked, CDK10-marked, RhoA-held or active.
One ATP per PKN2 mark and one per AKT1 Thr308. Implemented from the
equations. No run has exercised this module.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l01_cardiac import calcium
from runs.contributions.l01_pkn2_cdk10 import substrate as resting
from runs.contributions.l05_ins_eif4b import akt, pdpk, primed
from runs.contributions.l10_exchange import adp_c, atp_c
from runs.contributions.l10_nak import phosphate_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class Pkn2Activation(Component):
    source = (
        "PMID 10753910 and 34499618. PDPK1 marks the PKN2 activation "
        "loop, Thr816, and is read and retained. Borrow the 1/(U U T) "
        "PDPK1 transfer of l05_ins_eif4b with no PIP3 term, since the "
        "PRK and PDK1 complex survives PI3K inhibition. Calcium "
        "dependence is reported without a constant. Assume half response "
        "at 1 U free calcium, the scale used for calmodulin in l11_nos1. "
        "Rho, Piezo1 and Gq/G11 inputs are folded into that calcium term "
        "and the supplied cohort. Removal lumps an unidentified "
        "phosphatase at an assumed 0.25/T and returns unmarked PKN2."
    )
    upstream: Stock = reads_amount(U)
    resting: Stock = reads_amount(U)
    ready: Stock = reads_amount(U)
    ca: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    phosphate: Stock = reads_amount(U)
    activity = parameter(1 / (U * U * T), nonnegative=True)
    half = parameter(1 * U, within=(0.001, 1000))
    removal = parameter(0.25 / T, nonnegative=True)
    mark = cycle(rate=activity * upstream * resting * atp * ca / (half + ca),
                 per_cycle=[move(1, resting, ready), move(1, atp, adp)], publish_extent=True)
    clear = cycle(rate=removal * ready,
                  per_cycle=[move(1, ready, resting), form(1, phosphate)], publish_extent=True)


class Thr308Completion(Component):
    source = (
        "R-HSA-9860759, PMID 34499618. The paper shows that PKN2 is "
        "required for AKT1 Thr308 phosphorylation. Direct transfer is "
        "the Reactome reading and is assumed here. Borrow 1/(U U T), "
        "the PDPK1 Thr308 transfer of l05_ins_eif4b at full recruitment. "
        "No PIP3 term. Reactome places the substrate on PIP3 at the "
        "membrane, but the paper found PI3K activity unnecessary, so the "
        "soluble Ser473-marked pool is used. The kinase is read and "
        "retained. Direct PKN2 marking of eNOS Ser1179 from the same "
        "paper is not modeled."
    )
    kinase: Stock = reads_amount(U)
    primed: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    activity = parameter(1 / (U * U * T), nonnegative=True)
    thr308 = cycle(rate=activity * kinase * primed * atp,
                   per_cycle=[move(1, primed, product), move(1, atp, adp)], publish_extent=True)


ready = cell.stock(cytosol, "active_pkn2_pt816", U)
# Unmarked PKN2 keeps its sharing policy in l01_pkn2_cdk10 and primed
# AKT1 in l05_cpped1. Active PKN2 has one spender, its own removal.
parts: tuple[Component, ...] = (
    Pkn2Activation(upstream=pdpk, resting=resting, ready=ready, ca=calcium, atp=atp_c,
                   adp=adp_c, phosphate=phosphate_c).named("l10_pkn2_t816_activation"),
    Thr308Completion(kinase=ready, primed=primed, product=akt, atp=atp_c,
                     adp=adp_c).named("l10_pkn2_akt1_t308_completion"),
)
start: dict[Stock, Quantity] = {ready: 0 * U}
