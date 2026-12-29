"""Q9BXI2 RHEA:70799. PMID 12807890, reconstituted human ORC2
(SLC25A2), distinct from ORC1. Select L-ornithine uptake with
L-lysine or L-citrulline export across the inner membrane during a cytosolic ARG1
pulse. Omit uniport and alternative substrates. Rapid IMS exchange
is assumed. R-HSA-70634. Export one buffered proton with each neutral
citrulline as assumed for ORC1, balancing ornithine charge.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l03_orc1 import citrulline, inside as cit_m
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
    matrix_cit: Stock = reads_amount(U)
    cytosol_cit: Stock = reads_amount(U)
    # Borrow ORC1 midpoint as a comparison scale only. Assume
    # mutually exclusive matrix ligands for these two cycles.
    kc = parameter(2.52 * U, nonnegative=True)
    ko = parameter(0.4 * U, nonnegative=True)
    kl = parameter(0.32 * U, nonnegative=True)
    turnover = parameter(1 / T, nonnegative=True)
    _available = turnover * carrier * orn_c / (ko + orn_c) / (kl * kc + lys_m * kc + matrix_cit * kl)
    cit_export = cycle(
        rate=_available * matrix_cit * kl,
        per_cycle=[spend(1, orn_c), spend(1, matrix_cit), form(1, orn_m), form(1, cytosol_cit)],
        publish_extent=True,
    )
    exchange = cycle(
        rate=_available * lys_m * kc,
        per_cycle=[spend(1, orn_c), spend(1, lys_m), form(1, orn_m), form(1, lys_c)],
        publish_extent=True,
    )


active = cell.stock(matrix, "active_slc25a2", U)
route = OrnithineEntry(carrier=active, orn_c=outside, orn_m=inside, lys_c=lys_c, lys_m=lysine,
                       matrix_cit=cit_m, cytosol_cit=citrulline)
parts: tuple[Component, ...] = (
    route,
    synthesis(active, 0.05 * U / T, source="Balanced unit mitochondrial carrier delivery."),
    degradation(active, 0.05 / T, source="Borrow illustrative AASS 20 T lifetime."),
)
# At fixed ARG1 and CPS1 supply, add matrix lysine. Each exchange
# delivers one OTC substrate. Lysine export withholds lysine from
# KARS1 and slows delivery of citrulline to cytosolic ASS1.
start: dict[Stock, Quantity] = {active: 1 * U}
