"""Q96JP0. PMID 33398168 supports an overlapping recognition
class for FEM1A and FEM1C. Select only a soluble cohort compatible
with both in the existing optional FEM1A comparison. Overlap is a
cohort assumption, not a claim about all clients. Reuse the tagged
state because it identifies cargo after the ligase dissociates.
Compare FEM1A occupancy at equal exposed client and variable FEM1C.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l04_elob import ElonginExchange, pair
from runs.contributions.l09_fem1a import Recognition, client, donor, tagged
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class Fem1cCapture(Recognition):
    source = (
        "Match FEM1A encounter, release and package transfer at "
        "equal ligand and donor abundance. Assume equal affinity "
        "within the shared cohort. Each held unit contains one "
        "client, FEM1C, CUL2-RBX1 and ELOB/C."
    )


precursor = cell.stock(cytosol, "fem1c_nedd8_cul2_rbx1_sets", U)
active = cell.stock(cytosol, "active_crl2_fem1c", U)
held = cell.stock(cytosol, "fem1c_shared_clients", U)
parts: tuple[Component, ...] = (
    ElonginExchange(pair=pair, partner=precursor, complexed=active).named("assemble_fem1c"),
    Fem1cCapture(free=active, client=client, complexed=held, donor=donor, tagged=tagged),
    Access(pool=client).named("shared_fem1_clients_access"),
    Access(pool=precursor).named("fem1c_precursor_access"),
    Access(pool=active).named("assembled_fem1c_access"),
    Access(pool=held).named("bound_fem1c_access"),
    synthesis(precursor, 0 * U / T, source="Optional preactivated core plus FEM1C as in APPBP2."),
    degradation(precursor, 0.1 / T, source="Borrow APPBP2 free precursor lifetime."),
)
start: dict[Stock, Quantity] = {precursor: 0 * U, active: 0 * U, held: 0 * U}
