"""Optional late erythroid TRIM58 competes for free dynein-1.

Q8NG06, PMID 25241935 supports direct intermediate-chain recognition
and ubiquitination in vitro and proteasome-dependent loss of dynein
complex in cells. Assume only unassembled transport units expose a
competent intermediate chain. Compare BICD2-mediated cargo delivery
at matched starting motor pool. No effect inferred on nuclear fate.
"""

from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l11_dynactin import dynein
from runs.contributions.l09_erad import Delivery
from runs.contributions.l09_fem1a import Recognition, donor
from runs.contributions import l09_turnover as p
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class DyneinClearance(p.Process):
    source = (
        "Track loss of one functional motor equivalent per tagged "
        "intermediate chain commitment. Borrow one proteasome service "
        "interval for that chain, subsuming disassembly and retirement "
        "of the remaining partners without specifying their fate."
    )


active, bound, tagged, occupied, retired = (
    cell.stock(cytosol, name, U) for name in (
        "active_trim58", "trim58_dynein", "tagged_dynein", "proteasome_dynein", "retired_dynein",
    )
)
# Borrow FEM1A reversible capture and one-package commitment scales.
capture = Recognition(free=active, client=dynein, complexed=bound,
                      donor=donor, tagged=tagged).named("trim58_capture")
parts: tuple[Component, ...] = (
    capture, p.Access(pool=active).named("trim58_access"),
    p.Access(pool=bound).named("trim58_bound_access"),
    Delivery(extracted=tagged, available=p.free, occupied=occupied).named("deliver_dynein"),
    DyneinClearance(bound=occupied, free=p.free, products=retired),
    synthesis(active, 0 * U / T, source="Stage-specific pulse only."),
    degradation(active, 0.1 / T, source="Borrow FEM1A free lifetime of 10 T."),
)
# Add bound, tagged, occupied and retired to the motor balance.
# Occupied holds one slot and bound holds one TRIM58.
start: dict[Stock, Quantity] = {s: 0 * U for s in (active, bound, tagged, occupied, retired)}
