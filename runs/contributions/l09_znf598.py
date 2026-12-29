"""R-HSA-9948301 and PMID 36302773, mammalian disomes and hRQT
splitting. Select the K63-linked uS10 signal for RQT competence.
eS10 monoubiquitination alone does not qualify. Resolve only the
leading ribosome of each collision. The trailing ribosome remains
in the engaged cohort and is never released by this transfer.
"""

from cellmodel import Component, Flow, Quantity, Stock, T, U, control, parameter, reads_amount, reads_flow
from runs.contributions.l06_splitting import stalled, rqt
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class CollisionMarking(Component):
    source = (
        "Assume collision exposure in the l06_rqc pulse, sufficient "
        "charged E2 and ubiquitin as in l06_splitting. Approximate "
        "rapid occupancy by E*S/(K+E+S) as for RQT. Assume K=1 U "
        "and 6/T turnover to recover the 3/T dilute marking hazard "
        "at 1 U ligase. Total ligase includes transient complexes."
    )
    ligase: Stock = reads_amount(U)
    collisions: Stock = reads_amount(U)
    marking: Flow = reads_flow(U / T)
    scale = parameter(1 * U, within=(0.001, 1000))
    turnover = parameter(6 / T, nonnegative=True)
    recognize = control(
        target=marking,
        replace=turnover * ligase * collisions / (scale + ligase + collisions),
    )


active = cell.stock(cytosol, "active_znf598", U)
parts: tuple[Component, ...] = (
    CollisionMarking(ligase=active, collisions=stalled, marking=rqt.mark),
    synthesis(active, 0.05 * U / T, source="Assume supply matching RQT."),
    degradation(active, 0.05 / T, source="Borrow RQT 20 T lifetime."),
)
start: dict[Stock, Quantity] = {active: 1 * U}
