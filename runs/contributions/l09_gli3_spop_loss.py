"""SPOP-tagged nuclear GLI3 is lost at the nuclear proteasome.

Reactome R-HSA-5635854 (release 99, BlackBoxEvent, Hedgehog on
state): full-length GLI2 and GLI3 ubiquitinated by the CUL3:SPOP
ligase are degraded completely by the proteasome, which limits the
activator after pathway stimulation. The event cites PMID 20956384,
PMID 20154143, PMID 20360384 and PMID 19684112. No rate is reported.

l09_gli3_spop built SPOP docking and one ubiquitin transfer on the
doubly phosphorylated nuclear GLI3 and stopped there, noting that no
disposal was inferred from one modification. Add the loss that the
event names. The one tracked ubiquitin is read here as an effective
mark standing for the chain SPOP builds, an assumption. Tagged GLI3
takes a nuclear proteasome slot of l09_spop and ends as peptide
equivalents with both phosphates and its ubiquitin.

No route returns tagged GLI3 to the activator pool, so nothing is
reused. The competition is for nuclear slots with DAXX, FUBP1, SKI
and the tagged SMAD chains, each of which now waits longer while
GLI3 is engaged. SPOP was already released at transfer by
l09_gli3_spop, so no ligase is returned here. GLI2 has no SPOP route
in the cell yet and is not built. Silent without the supplied
doubly phosphorylated GLI3 pulse and SPOP.

Compare tagged and lost GLI3, and DAXX and SMAD processing, at equal
GLI3 across nuclear slot supply. Count GLI3 in the busy and peptide
stocks. Implemented without execution.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l09_erad import Delivery
from runs.contributions.l09_gli3_spop import released
from runs.contributions.l09_spop import nuclear_slots
from runs.contributions.l09_turnover import Process
from runs.nuclear_inventory import cell, nucleus


class NuclearGli3Delivery(Delivery):
    source = (
        "R-HSA-5635854. Assumed. Borrow the shared 0.5/(U T) "
        "encounter between tagged cargo and nuclear proteasome slots."
    )


class NuclearGli3Loss(Process):
    source = (
        "R-HSA-5635854, complete degradation. Borrow the 0.75/T "
        "completion of l09_turnover. Peptides counted in parent "
        "equivalents, with the two phosphates and the ubiquitin."
    )


busy = cell.stock(nucleus, "proteasome_ub_two_p_gli3", U)
products = cell.stock(nucleus, "two_p_gli3_peptide_equivalents", U)
parts: tuple[Component, ...] = (
    NuclearGli3Delivery(extracted=released, available=nuclear_slots,
                        occupied=busy).named("l09_deliver_nuclear_gli3"),
    NuclearGli3Loss(bound=busy, free=nuclear_slots,
                    products=products).named("l09_process_nuclear_gli3"),
)
start: dict[Stock, Quantity] = {busy: 0 * U, products: 0 * U}
