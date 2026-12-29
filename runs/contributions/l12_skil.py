"""P12757. PMID 10531062 supports SnoN association with SMAD2
and SMAD4 and N-CoR-dependent transcriptional repression. Assume
permissive corepressor and a single SKIL binding opportunity on the
l07_rbpms reporter. No direct sequence recognition assigned to SKIL.
PMC1952153 supports Arkadia-dependent loss of SnoN. Transfer the
clearance mechanism to the shared activated SMAD2/4 reporter as a
hypothesis. Exclude delayed SKIL induction over this early pulse.

At fixed SKI and RNF111 input compare l07_rbpms.message and SKI
clearance as SnoN varies. Count repressed with the two SMAD2 marks,
SMAD4 and promoter. One SKIL moves from free to bound and either
returns or enters shared nuclear turnover through a single tag package.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l07_rbpms import occupied
from runs.contributions.l09_erad import Delivery
from runs.contributions.l09_rnf111 import ReporterSilencing, active
from runs.contributions.l09_spop import nuclear_donor, nuclear_slots
from runs.contributions.l09_turnover import Access, Process
from runs.contributions.l09_uba6 import ubiquitin
from runs.nuclear_inventory import cell, nucleus


class SnoNRepression(ReporterSilencing):
    source = (
        "Use the SKI port for SnoN. Match SKI unit 1/T binding, 2 T "
        "residence and ubiquitin-assisted Arkadia commitment. Competition "
        "for occupied promoter uses the existing l09_rnf111 allocation."
    )


snon, repressed, tagged, busy, products = (
    cell.stock(nucleus, name, U) for name in (
        "free_skil", "smad_reporter_skil", "tagged_skil", "proteasome_skil", "skil_peptide_equivalents",
    )
)
parts: tuple[Component, ...] = (
    SnoNRepression(trimer=occupied, ski=snon, repressed=repressed, ligase=active,
                   donor=nuclear_donor, ub=ubiquitin, tagged=tagged),
    Access(pool=repressed).named("skil_reporter_access"),
    # Free SnoN has a second draw from the SMAD3:SMAD4 trimer in
    # l04b_skil_ncor_smad, so its one policy is published here with the
    # declaration, as l09_rnf111 does for free SKI.
    Access(pool=snon).named("free_skil_access"),
    Delivery(extracted=tagged, available=nuclear_slots, occupied=busy).named("deliver_skil"),
    Process(bound=busy, free=nuclear_slots, products=products).named("process_skil"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (snon, repressed, tagged, busy, products)}
