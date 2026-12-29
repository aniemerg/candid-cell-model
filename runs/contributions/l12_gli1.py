"""Conditional cytosolic GLI1 turnover. PMID 26843621, human cells,
supports AMPK phosphorylation of Ser408. PMID 28562331 connects AMPK
to beta-TrCP-dependent GLI1 disposal. Assume the supplied cohort has
all other recognition determinants in place. Follow PER1 competition
at fixed donor abundance. No general transcription response inferred.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l05_ampk_eef2k import AMPKInput, KinaseAccess, active as gamma2, gamma3, alpha2
from runs.contributions.l05_gamma1 import active, amp
from runs.contributions.l09_btrc import PerRecognition, active as ligase, donor
from runs.contributions.l09_erad import Delivery
from runs.contributions.l09_turnover import Access, Process, free
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class GliMark(AMPKInput):
    source = (
        "Gamma regulates AMP sensing. Assign transfer to the alpha "
        "site of the assembled active trimer without isoform specificity. "
        "Reuse the kinase substrate port for GLI1, borrowing the eEF2K "
        "0.4/T unit-input scale. PMID 26542978, 5 mM ATP. Borrow "
        "tenfold ceiling for gamma1 and gamma2 and no direct boost "
        "for gamma3. Assume equal access to GLI1 at basal activity."
    )


class GliRecognition(PerRecognition):
    source = (
        "Borrow PER1 ligase encounter, dissociation and charged package "
        "consumption for GLI1. Assume phosphate follows tagged substrate "
        "into peptide equivalents over this short interval."
    )


client, marked, bound, tagged, busy, products = (
    cell.stock(cytosol, name, U) for name in (
        "accessible_gli1", "gli1_pser408", "scf_btrc_gli1", "tagged_gli1",
        "proteasome_gli1", "gli1_peptide_equivalents",
    )
)
parts: tuple[Component, ...] = (
    KinaseAccess(kinase=client).named("gli1_access"),
    *(GliMark(trimer=trimer, kinase=client, marked=marked, atp=atp_c, adp=adp_c,
              signal=amp, boost=boost).named("gli1_" + suffix)
      for trimer, boost, suffix in ((active, 9, "a2b2g1"), (gamma2, 9, "a1b1g2"),
                                    (gamma3, 0, "a1b1g3"), (alpha2, 0, "a2b1g3"))),
    GliRecognition(ligase=ligase, client=marked, bound=bound, package=donor, tagged=tagged),
    Access(pool=bound).named("bound_gli1_access"),
    Delivery(extracted=tagged, available=free, occupied=busy).named("deliver_gli1"),
    Process(bound=busy, free=free, products=products).named("process_gli1"),
)
# Sum all six states for GLI1, count bound toward SCF and busy toward proteasomes.
start: dict[Stock, Quantity] = {s: 0 * U for s in (client, marked, bound, tagged, busy, products)}
