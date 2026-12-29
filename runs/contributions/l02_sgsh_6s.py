"""PMID 3707548 purified human liver sulphamidase. Select the
iduronate-adjacent cohort where a terminal 6-O sulfate increases
N-desulfation and affinity. Keep the O sulfate on GlcN6S, distinct
from the unsulfated HGSNAT substrate and N-acetylated GNS substrate.
Leave subsequent order unresolved.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l08_sulf1 import alternative, lysosome
from runs.contributions.l09_acan_mmp13 import AggrecanCollagenase
from runs.contributions.l09_sgsh import sgsh, sulfate
from runs.contributions.l09_turnover import Access
from runs.nuclear_inventory import cell


class SulfatedEndCapture(AggrecanCollagenase):
    source = (
        "Assume twofold dilute capture relative to l09_sgsh for "
        "the reported direction, then 1 T hydrolysis with buffered "
        "water. One SGSH site per committed end."
    )


held = cell.stock(lysosome, "sgsh_bound_glcns6s_end", U)
exposed = cell.stock(lysosome, "hs_terminal_glcn6s", U)
parts: tuple[Component, ...] = (
    Access(pool=sgsh).named("sgsh_free_access"),
    SulfatedEndCapture(enzyme=sgsh, substrate=alternative, bound=held,
                       residual=exposed, released=sulfate, capture=2 / (U * T), finish=1 / T),
)
# Compare acetyl-CoA use downstream of edited ends at fixed surface
# input. Alternative, held and exposed each retain one O sulfate.
start: dict[Stock, Quantity] = {held: 0 * U, exposed: 0 * U}
