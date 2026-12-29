"""Optional muscle-cell pulse. R03 CPX-8262 inferred 2:2:2 assembly.

PMID 30986853 links KLHL41 to NRAP ubiquitination and loss in muscle
models. The flat whole-complex loss here now stands for routes other than
the adaptor ubiquitination of l09_klhl41_auto (PMID 15983046). Keep that fate specific to NRAP. The nonproteolytic stabilization
of nebulin fragments (PMC5589419) does not justify degrading nebulin.
Only accessible NRAP is counted. Myofibril assembly remains outside scope.
"""

from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l09_spop import Assembly, Tagging, core_c
from runs.contributions.l09_fem1a import donor
from runs.contributions.l09_erad import Delivery
from runs.contributions.l09_turnover import Access, Process, free
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


adaptor = cell.stock(cytosol, "klhl41_dimer", U)
active = cell.stock(cytosol, "active_crl3_klhl41", U)
client = cell.stock(cytosol, "accessible_nrap", U)
tagged = cell.stock(cytosol, "tagged_nrap", U)
busy = cell.stock(cytosol, "proteasome_nrap", U)
products = cell.stock(cytosol, "nrap_peptide_equivalents", U)
# Match KLHL15 rates to isolate competition for the paired CUL3 sets.
# A positive adaptor pulse competes with KLHL5 even before NRAP tagging.
assembly = Assembly(core=core_c, adaptor=adaptor, active=active).named("assemble_klhl41")
# The flat loss below and the adaptor ubiquitination of l09_klhl41_auto both
# draw on the assembled ligase. One policy, here with its owner.
access = Access(pool=active).named("crl3_klhl41_access")
tagging = Tagging(ligase=active, donor=donor, client=client, tagged=tagged).named("tag_nrap")
parts: tuple[Component, ...] = (
    assembly, access, tagging,
    synthesis(adaptor, 0 * U / T, source="Finite pulse only, muscle expression off by default."),
    degradation(active, 0.1 / T, source="Assume whole-complex loss as in KLHL5."),
    Delivery(extracted=tagged, available=free, occupied=busy).named("deliver_nrap"),
    Process(bound=busy, free=free, products=products).named("process_nrap"),
)
# Sum accessible + tagged + busy + peptide equivalents for total NRAP.
start: dict[Stock, Quantity] = {
    adaptor: 0 * U, active: 0 * U, client: 0 * U,
    tagged: 0 * U, busy: 0 * U, products: 0 * U,
}
