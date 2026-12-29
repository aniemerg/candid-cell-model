"""Replace preassembled GLUT4 sites and partner sets by a pulse
of STX6-VTI1A-STX16 targets. Vary free VPS45 at matched TRARG1 and
endosomal GLUT4. Compare GARP fusion and storage reloading. Count one
VPS45, STX6 and VTI1A per site or dissociated partner set. Count
STX16 only in sites and other explicit STX16 states.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount, spend
from runs.contributions.l08_stx16 import sites
from runs.contributions.l09_turnover import Access
from runs.contributions.l11_stx6 import target
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class StoreCommitment(Component):
    source = (
        "Q9NRW7 PMID 23741049 comparable VPS45 and STX16 abundance "
        "in 3T3-L1 adipocytes and impaired GLUT4 storage sorting on "
        "VPS45 loss. Select STX6-associated STX16 (PMID 16828707) "
        "with VTI1A and one VPS45 per effective site. This is a "
        "reservation of compatible components, no binding order inferred. "
        "Use l08_stx16 1 T unit encounter. After commitment retain "
        "VPS45 with partners upon dissociation for this pulse. "
        "Hepatocyte 79800 copies/cell (PMID 35579278 row 9402) "
        "does not establish available adipocyte copies or U."
    )
    target: Stock = reads_amount(U)
    sm: Stock = reads_amount(U)
    site: Stock = reads_amount(U)
    allocation = parameter(1 / (U * T), nonnegative=True)
    recruit = cycle(rate=allocation * target * sm,
                    per_cycle=[move(1, target, site), spend(1, sm)], publish_extent=True)


free = cell.stock(cytosol, "available_vps45", U)
parts: tuple[Component, ...] = (
    StoreCommitment(target=target, sm=free, site=sites),
    Access(pool=free).named("vps45_access"),
    synthesis(free, 0 * U / T, source="Optional unbound VPS45 cohort."),
    degradation(free, 0.05 / T, source="Assume 20 T lifetime. Hepatocyte half-lives "
                "34.431/36.599 h (PMID 29449567 row 5345) cannot set adipocyte free lifetime in T."),
)
start: dict[Stock, Quantity] = {free: 0 * U}
