"""Q9BXI2 RHEA:70799. PMID 12807890, reconstituted human ORC2
(SLC25A2), distinct from ORC1. Select L-ornithine uptake with
L-lysine export across the inner membrane during a cytosolic ARG1
pulse. Omit uniport and alternative substrates. Rapid IMS exchange
is assumed. Equal net charges mean no electrical debit.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l03_aass import lysine
from runs.contributions.l03_cps1 import ornithine as inside
from runs.contributions.l03_slc25a29 import lys_c
from runs.contributions.l06_arg1 import ornithine as outside
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class OrnithineEntry(Component):
    source = (
        "For a sensitivity comparison choose 1 mM/U on both faces. "
        "Use apparent 0.4 mM ornithine and 0.32 mM lysine affinities "
        "as independent half responses without inferring sided affinity. "
        "Assume 1/T maximum exchange per active carrier and low reverse "
        "flux during the initial pulse."
    )
    carrier: Stock = reads_amount(U)
    orn_c: Stock = reads_amount(U)
    orn_m: Stock = reads_amount(U)
    lys_c: Stock = reads_amount(U)
    lys_m: Stock = reads_amount(U)
    ko = parameter(0.4 * U, nonnegative=True)
    kl = parameter(0.32 * U, nonnegative=True)
    turnover = parameter(1 / T, nonnegative=True)
    exchange = cycle(
        rate=turnover * carrier * orn_c / (ko + orn_c) * lys_m / (kl + lys_m),
        per_cycle=[spend(1, orn_c), spend(1, lys_m), form(1, orn_m), form(1, lys_c)],
        publish_extent=True,
    )


active = cell.stock(matrix, "active_slc25a2", U)
route = OrnithineEntry(carrier=active, orn_c=outside, orn_m=inside, lys_c=lys_c, lys_m=lysine)
parts: tuple[Component, ...] = (
    route,
    synthesis(active, 0.05 * U / T, source="Balanced unit mitochondrial carrier delivery."),
    degradation(active, 0.05 / T, source="Borrow illustrative AASS 20 T lifetime."),
)
# At fixed ARG1 and CPS1 supply, add matrix lysine. Each exchange
# delivers one OTC substrate and withholds one lysine from KARS1.
start: dict[Stock, Quantity] = {active: 1 * U}
