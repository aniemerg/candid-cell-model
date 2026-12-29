"""SCF-Skp2 retires the CDK4-phosphorylated p130 after it lets E2F4 go.

R-HSA-1363331 (Reactome release 99, Cyclin D associated events in G1):
ubiquitination of p130 (RBL2) by SCF-Skp2, with CKS1B among the selected
roles of the catalyst group. PMID 12435635 (Tedesco et al. 2002, Genes Dev):
p130 is regulated by phosphorylation-dependent proteolysis through
SCF-Skp2, and the CDK-dependent phosphorylation of its destruction box is
what licenses that degradation.

l10_rbl2_cdk4 has cyclin D-CDK4 phosphorylate the p130 in the E2F4:DP1
module, which releases the heterodimer and leaves a phosphorylated p130 with
only a first-order loss. l09_skp2 keeps the CKS1-competent SCF-Skp2 that
tags phospho-p27. Join them: that same ligase commits phosphorylated p130
with one nuclear package of l09_polr1a and the nuclear proteasome of
l09_spop digests it.

So p130 and p27 now compete for one ligase and for nuclear proteasome slots,
and a CDK4 pulse both frees E2F4:DP1 and removes the pocket protein for
good, instead of letting PP2A restore it in l06_rbl2_pp2a. The p130 cohort
is optional and starts at zero, so the default cell is unchanged.

The first-order loss in l10_rbl2_cdk4 stays its owner's and now stands for
the routes that need no ligase. CKS1B is implicit in the competent receptor
of l09_skp2, as it is for p27. Compare restored p130, tagged p27 and free
E2F4:DP1 across CDK4 inputs. Implemented, not exercised.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l09_erad import Delivery
from runs.contributions.l09_polr1a import donor as nuclear_donor
from runs.contributions.l09_skp2 import active
from runs.contributions.l09_spop import Tagging, nuclear_slots
from runs.contributions.l09_turnover import Access, Process
from runs.contributions.l10_rbl2_cdk4 import marked
from runs.nuclear_inventory import cell, nucleus


class PocketProteinTagging(Tagging):
    source = (
        "R-HSA-1363331 and PMID 12435635 for the ligase, the substrate and "
        "the phosphorylation requirement, with no rate reported. Reuse the "
        "1/(U² T) commitment of l09_spop, the same law l09_skp2 uses for "
        "p27, with one precharged nuclear package standing for the chain. "
        "Only the phosphorylated form is exposed, which is the destruction "
        "box requirement; how many of the 22 sites matter is not resolved."
    )


tagged, busy, products = (
    cell.stock(nucleus, name, U) for name in (
        "tagged_phospho_rbl2", "proteasome_rbl2", "rbl2_peptide_equivalents",
    )
)
# The ligase, the phosphorylated p130, the packages and the nuclear slots
# keep their declarations, starting amounts and policies with their owners.
parts: tuple[Component, ...] = (
    PocketProteinTagging(ligase=active, donor=nuclear_donor, client=marked,
                         tagged=tagged).named("l09_skp2_tags_rbl2"),
    Delivery(extracted=tagged, available=nuclear_slots, occupied=busy).named("l09_deliver_rbl2"),
    Process(bound=busy, free=nuclear_slots, products=products).named("l09_process_rbl2"),
    Access(pool=tagged).named("l09_tagged_phospho_rbl2_access"),
)
# Each tagged or proteasome-bound unit counts one p130 with its three CDK4
# phosphates and its ubiquitin package until the peptides are counted.
start: dict[Stock, Quantity] = {s: 0 * U for s in (tagged, busy, products)}
