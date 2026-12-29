"""Q6NUI6 PMID 25451920. CHADL binds collagen and suppresses
in vitro fibrillogenesis by >90% at 5:1 collagen to CHADL. Model
a cartilage type II application as an extrapolation. Assume
one masked collagen trimer per CHADL and competition with COMP
and type XI alignment. The strong substoichiometric assay effect
may involve nucleation or elongation, so do not fit it as bulk
trimer occupancy. Compare COMP pair formation and II/XI contacts
at fixed type II delivery. Count three alpha1(II) chains per complex.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l02_col2a1 import fibril
from runs.contributions.l02_integrin_ii import MatrixContact
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class ChadlMask(MatrixContact):
    source = (
        "Borrow COMP 1/(U T) encounter and 1/T escape without "
        "assigning a measured affinity. Release intact collagen."
    )


free = cell.stock(cytosol, "matrix_chadl", U)
held = cell.stock(cytosol, "matrix_chadl_collagen_ii", U)
parts: tuple[Component, ...] = (
    ChadlMask(receptor=free, matrix=fibril, bound=held, release=1 / T),
    Access(pool=free).named("chadl_access"),
    synthesis(free, 0 * U / T, source="Optional cartilage delivery."),
    degradation(free, 0.05 / T, source="Borrow COMP 20 T free lifetime."),
)
start: dict[Stock, Quantity] = {free: 0 * U, held: 0 * U}
