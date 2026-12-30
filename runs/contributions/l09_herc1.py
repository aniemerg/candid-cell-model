"""Q15751. PMC6101136 reports HERC1-dependent C-RAF ubiquitylation
and proteasomal turnover in human cells including HEK293T. Limit the
comparison to the accessible cytosolic pool released by SHOC2 before
PAK5 action. This is an exposure assumption, not phosphosite selectivity.
Include tagged, engaged and peptide equivalents in the RAF1 balance.
"""

from cellmodel import Component, Quantity, Stock, T, U
from runs import expression_sources
from runs.contributions.l07_shoc2 import raf1
from runs.contributions.l09_erad import Delivery
from runs.contributions.l09_fem1a import donor
from runs.contributions.l09_spop import Tagging
from runs.contributions.l09_turnover import Access, Process, free
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class RafCommitment(Tagging):
    source = (
        "Assume one charged E2 package sufficient for HECT relay and "
        "K48 chain formation. Borrow 1/(U² T) cytosolic commitment "
        "coefficient in absence of RAF-specific kinetic data."
    )


enzyme = cell.stock(cytosol, "active_herc1", U)
tagged = cell.stock(cytosol, "k48_tagged_raf1", U)
busy = cell.stock(cytosol, "proteasome_raf1", U)
products = cell.stock(cytosol, "raf1_peptide_equivalents", U)
parts: tuple[Component, ...] = (
    RafCommitment(ligase=enzyme, donor=donor, client=raf1, tagged=tagged),
    Access(pool=raf1).named("cleared_raf1_access"),
    Delivery(extracted=tagged, available=free, occupied=busy).named("deliver_raf1"),
    Process(bound=busy, free=free, products=products).named("process_raf1"),
    synthesis(enzyme, 0.1 * U / T, source="Assume balanced replacement at 1 U."),
    degradation(enzyme, 0.1 / T, source="Borrow 10 T cytosolic ligase lifetime."),
)
start: dict[Stock, Quantity] = {enzyme: 1 * U, tagged: 0 * U, busy: 0 * U, products: 0 * U}


# HERC1 (UniProt Q15751, GO:0005085) supplies the cytosol pool read by RafCommitment.
# Assume effective cytosolic competence at chain release. Count each completed chain once
# after any delivery steps.
# Resolve a positive source through expression_sources.DETAILED. Keep the original loss.
expression_birth = expression_sources.replace_supply(
    parts, "HERC1", enzyme, route="rapid", existing_message=True,
)
parts = expression_birth.parts
start.update(expression_birth.start)
