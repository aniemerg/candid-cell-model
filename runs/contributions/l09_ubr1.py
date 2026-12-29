"""O95260 RHEA:10208. l12_ntaq1 owns ATE1 and the Arg-tRNA debit.
PMID 20835242 human UBR-box structures and binding measurements
support N-terminal arginine recognition. In an optional accessible
client cohort assume the remaining context also permits ubiquitination.
No transfer of peptide affinity to intact client kinetics.
"""

from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l12_ntaq1 import modified
from runs.contributions.l09_btrc import PerRecognition
from runs.contributions.l09_erad import Delivery
from runs.contributions.l09_fem1a import donor
from runs.contributions.l09_turnover import Access, Process, free
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class ArgRecognition(PerRecognition):
    source = (
        "Assume reversible capture with 1 T unit-input encounter and "
        "2 T residence. One charged donor package commits an eligible "
        "client at 1/(U T) while releasing UBR1. No free arginine is "
        "returned before further peptide hydrolysis."
    )


active = cell.stock(cytosol, "active_ubr1", U)
bound = cell.stock(cytosol, "ubr1_arginylated_glu_client", U)
tagged = cell.stock(cytosol, "tagged_arginylated_glu_client", U)
occupied = cell.stock(cytosol, "proteasome_arginylated_glu_client", U)
products = cell.stock(cytosol, "arginylated_glu_client_peptides", U)
parts: tuple[Component, ...] = (
    ArgRecognition(ligase=active, client=modified, bound=bound, package=donor, tagged=tagged),
    Access(pool=active).named("ubr1_access"),
    Access(pool=bound).named("ubr1_bound_access"),
    Delivery(extracted=tagged, available=free, occupied=occupied).named("deliver_ubr1_client"),
    Process(bound=occupied, free=free, products=products).named("process_ubr1_client"),
    synthesis(active, 0 * U / T, source="Optional UBR1 pulse enables the downstream route."),
    degradation(active, 0.05 / T, source="Borrow ATE1 20 T effective lifetime for idle UBR1."),
)
# Include all four client states below in the client and transferred Arg totals.
start: dict[Stock, Quantity] = {
    active: 0 * U, bound: 0 * U, tagged: 0 * U, occupied: 0 * U, products: 0 * U,
}
