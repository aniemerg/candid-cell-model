"""Q8N8W4 RHEA:55264. PMID 28248318 identifies TAG donation
and PMID 30361410 supports droplet recruitment by ABHD5. Assume
epidermal membrane contact and rapid exchange with the existing
ABHD5 pool. Model a twofold maximal recruitment enhancement at
1 U half-response. Set fully recruited hazard to ALOX12B's 0.5/T
at unit partners. Retain the specific C30 acceptor and TAG chain
inventory apart from palmitoyl lipid pools. Compare SDR9C7 output
at fixed oxygen. Three linoleoyl groups become two on DAG plus
one on the ester, with no free linoleate required."""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis
from cellmodel import move
from runs.contributions.l03_abhd5 import available
from runs.contributions.l05_alox12b import ester


class DropletTransacylation(Component):
    source = __doc__
    active: Stock = reads_amount(U)
    tag: Stock = reads_amount(U)
    acceptor: Stock = reads_amount(U)
    dag: Stock = reads_amount(U)
    helper: Stock = reads_amount(U)
    ester: Stock = reads_amount(U)
    transfer = parameter(0.5 / (U * U * T), nonnegative=True)
    _recruited = active * (0.5 + 0.5 * helper / (1 * U + helper))
    esterify = cycle(rate=transfer * _recruited * tag * acceptor,
                     per_cycle=[move(1, tag, dag), move(1, acceptor, ester)],
                     publish_extent=True)


active = cell.stock(cytosol, "competent_pnpla1", U)
tag = cell.stock(cytosol, "droplet_trilinolein", U)
acceptor = cell.stock(cytosol, "omega_hydroxy_c30_ceramide", U)
dag = cell.stock(cytosol, "droplet_dilinoleoylglycerol", U)
reaction = DropletTransacylation(
    active=active,
    tag=tag,
    acceptor=acceptor,
    dag=dag,
    helper=available,
    ester=ester,
)
parts: tuple[Component, ...] = (reaction, *(
    process for enzyme in (active,) for process in (
        synthesis(enzyme, 0 * U / T, source="No sustained supply in the conditional pulse."),
        degradation(enzyme, 0.1 / T, source="Assume slow loss with 10 T mean lifetime."),
    )
))
start: dict[Stock, Quantity] = {
    active: 0 * U,
    tag: 0 * U,
    acceptor: 0 * U,
    dag: 0 * U,
}
