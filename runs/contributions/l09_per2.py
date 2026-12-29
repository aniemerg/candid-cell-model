"""Reactome R-HSA-9932510. PMID 15767683 supports CKIepsilon-dependent
beta-TrCP recruitment and proteasomal turnover for murine PER2. Apply
to a human PER2 pulse bearing a degradation-promoting mark only.
Leave PER3 unresolved. The bulk l07_clock family already has loss.
"""

from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l09_btrc import active, PerRecognition
from runs.contributions.l09_erad import Delivery
from runs.contributions.l09_fem1a import donor
from runs.contributions.l09_turnover import Access, Process, free
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class Per2Recognition(PerRecognition):
    source = (
        "R-HSA-9932510. Assume equal PER1 and PER2 encounter and transfer "
        "coefficients of 1/(U T), with 0.5/T unbinding. One donor "
        "package commits a client. Both outcomes return intact SCF."
    )


client = cell.stock(cytosol, "degron_phosphorylated_per2", U)
bound = cell.stock(cytosol, "scf_btrc_phospho_per2", U)
tagged = cell.stock(cytosol, "tagged_phospho_per2", U)
occupied = cell.stock(cytosol, "proteasome_per2", U)
products = cell.stock(cytosol, "per2_peptide_equivalents", U)
parts: tuple[Component, ...] = (
    Per2Recognition(ligase=active, client=client, bound=bound, package=donor, tagged=tagged),
    Access(pool=bound).named("bound_per2_access"),
    Delivery(extracted=tagged, available=free, occupied=occupied).named("deliver_per2"),
    Process(bound=occupied, free=free, products=products).named("process_per2"),
)
# The pulse total includes both occupied enzymes and cumulative products.
start: dict[Stock, Quantity] = {
    client: 0 * U, bound: 0 * U, tagged: 0 * U, occupied: 0 * U, products: 0 * U,
}
