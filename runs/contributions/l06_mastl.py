"""R-HSA-2430533, CDK1 phosphorylates MASTL. This cell had the output of
Greatwall without Greatwall: l11_ensa starts from a supplied cohort of
Ser67-phosphorylated ENSA and states that no continuing Greatwall input
is modeled, so the mark had no maker. This adds the kinase, activated
the way the event describes, and lets it make that mark.

Enzyme and molecular form: the mitotic cyclin B1-CDK1 pair of
l04_rnmt_t77, phosphorylating MASTL and leaving the active kinase;
Reactome lists CCNB1 in the catalyst. What distinguishes the changed
form downstream: only the phosphorylated MASTL phosphorylates ENSA at
Ser67, and only the Ser67 form of ENSA binds the B55 holoenzyme tightly
in l11_ensa. That holoenzyme is the one l04_phax supplies and that now
also returns p107 (l06_rbl1_pp2a), p130 (l06_rbl2_pp2a) and FOXM1
(l06_foxm1_pp2a) to their unphosphorylated forms, so Greatwall activity
holds the phosphatase away from all of them. That is the mitotic switch
this cell was missing: CDK1 turns on the kinase whose product sequesters
the phosphatase that would otherwise undo CDK1's own marks.

Two ATP are counted, one for the MASTL mark and one for the ENSA mark.
The several CDK1 sites and the autophosphorylation that MASTL also needs
are lumped into one effective activating mark, and no phosphatase is
assigned to reverse it: that is a gap, not a zero.
Implemented and parse-checked only. Not exercised in a run.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l04_rnmt_t77 import pair
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_exchange import adp_c, atp_c
from runs.contributions.l11_ensa import free as ensa, marked as phospho_ensa
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class GreatwallActivation(Component):
    source = (
        "R-HSA-2430533 with PMID 22354989, 16600872 and 21444715 as "
        "its references, as recalled and not re-read here: cyclin "
        "B-CDK1 phosphorylates MASTL during mitotic entry and the "
        "phosphorylated kinase then marks ENSA and ARPP19 on the "
        "serine that makes them PP2A-B55 inhibitors. No rate is "
        "reported. Borrowed: the 1/(U U T) unit-pool transfer this "
        "cell uses for CDK1 marks, as in l10_lbr_s71, for both steps. "
        "Assumed: one effective activating mark instead of the "
        "several sites and the autophosphorylation, one ENSA mark per "
        "turn with the kinase retained, and rapid nucleocytosolic "
        "exchange, since the CDK1 pair is indexed in the nucleus and "
        "ENSA in the cytosol. ARPP19, which l08_arpp19 keeps "
        "separately, is not marked here."
    )
    kinase: Stock = reads_amount(U)
    latent: Stock = reads_amount(U)
    active: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    activation = parameter(1 / (U * U * T), nonnegative=True)
    transfer = parameter(1 / (U * U * T), nonnegative=True)
    activate = cycle(rate=activation * kinase * latent * atp,
                     per_cycle=[move(1, latent, active), move(1, atp, adp)],
                     publish_extent=True)
    mark = cycle(rate=transfer * active * substrate * atp,
                 per_cycle=[move(1, substrate, product), move(1, atp, adp)],
                 publish_extent=True)


# Owned here: latent and active MASTL. The CDK1 pair keeps its owner
# (l04_rnmt_t77), both ENSA forms keep l11_ensa with the policies there,
# and the adenylates keep l10_exchange.
latent = cell.stock(cytosol, "latent_mastl", U)
active = cell.stock(cytosol, "active_phospho_mastl", U)
parts: tuple[Component, ...] = (
    GreatwallActivation(kinase=pair, latent=latent, active=active, substrate=ensa,
                        product=phospho_ensa, atp=atp_c, adp=adp_c).named("l06_mastl_activation"),
    Access(pool=latent).named("l06_latent_mastl_access"),
    synthesis(latent, 0 * U / T, source="Optional MASTL cohort. No Translation makes it yet."),
    degradation(latent, 0.1 / T, source="Assume 10 T lifetime for the unphosphorylated kinase."),
    degradation(active, 0.1 / T, source=(
        "Assume the same 10 T for the active form, absorbing the "
        "phosphatase that would reverse the activating mark, which is "
        "not resolved here."
    )),
)
start: dict[Stock, Quantity] = {latent: 0 * U, active: 0 * U}
