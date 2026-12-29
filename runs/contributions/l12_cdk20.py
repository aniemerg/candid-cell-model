"""Q8IZL9, PMC1636783 and PMC3321000. Use the proposed CCRK
activation of ICK/CILK1 at Thr157 on a Tyr159-primed cohort.
Resolve phosphorylation on the cytosolic side before delivery to
the tip. Timing and compartment ordering are hypotheses. Count
only fully activated kinase in the KIF3A marking step.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, move, parameter, reads_amount
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l12_cilk1 import kinase
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class TipKinaseSupply(Component):
    source = (
        "Assume permissive transport, 1/T phosphorylation at unit "
        "CDK20 and ATP and 1 T delivery as in l06_ift74. Neglect "
        "dephosphorylation during transit. Initial Tyr phosphate is "
        "prepaid and each completed transfer consumes one ATP."
    )
    enzyme: Stock = reads_amount(U)
    primed: Stock = reads_amount(U)
    ready: Stock = reads_amount(U)
    tip: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    transfer = parameter(1 / (U * U * T), nonnegative=True)
    transit = parameter(1 / T, nonnegative=True)
    activate = cycle(rate=transfer * enzyme * primed * atp,
                     per_cycle=[move(1, primed, ready), move(1, atp, adp)], publish_extent=True)
    deliver = flow(source=ready, target=tip, rate=transit * ready, publish_total=True)


enzyme = cell.stock(cytosol, "active_cdk20", U)
primed = cell.stock(cytosol, "cilk1_py159", U)
ready = cell.stock(cytosol, "cilk1_pt157_py159", U)
reaction = TipKinaseSupply(enzyme=enzyme, primed=primed, ready=ready, tip=kinase, atp=atp_c, adp=adp_c)
parts: tuple[Component, ...] = (
    reaction,
    synthesis(enzyme, 0 * U / T, source="Optional cytosolic CCRK pulse."),
    degradation(enzyme, 0.1 / T, source="Borrow 10 T CILK1 active lifetime."),
)
# Substitute primed for tip input and retain the existing tip loss.
start: dict[Stock, Quantity] = {enzyme: 0 * U, primed: 0 * U, ready: 0 * U}
