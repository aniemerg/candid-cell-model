"""A candidate TMEM68 route for ER triglyceride formation.

R03 Q96MH6 621730 (IDA, RHEA:14057). Human cell lipidomics, PMID
37648867 Fig 4, identified decreases in DAG and PC species with DIESL
activity. Choose diacyl-PC as a candidate donor. Direct transfer and
sn-2 selectivity are assumptions. Do not infer a specific TAG acyl
composition or delivery to the droplet lipase.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l01_pitpna import er_pc
from runs.contributions.l12_pigg import dag
from runs.contributions.l12_pnpla6 import lpc
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class PhospholipidTransfer(Component):
    source = (
        "RHEA:14057. Transfer one acyl group to accessible 1,2-DAG. "
        "Assume rapid leaflet exchange and count residual 1-acyl LPC in "
        "the PNPLA6 substrate pool. Leave TMX1 regulation implicit in "
        "active enzyme abundance. Approximate low occupancy at the same "
        "synthetic unit-input transfer scale as PIGG. ER PC access is "
        "already shared by PITPNA and retinol esterification."
    )
    active: Stock = reads_amount(U)
    pc: Stock = reads_amount(U)
    dag: Stock = reads_amount(U)
    lpc: Stock = reads_amount(U)
    tag: Stock = reads_amount(U)
    activity = parameter(0.5 / (U * U * T), nonnegative=True)
    transfer = cycle(
        rate=activity * active * pc * dag,
        per_cycle=[spend(1, pc), spend(1, dag), form(1, lpc), form(1, tag)],
        publish_extent=True,
    )


active = cell.stock(cytosol, "er_active_tmem68", U)
tag = cell.stock(cytosol, "er_tag", U)
reaction = PhospholipidTransfer(active=active, pc=er_pc, dag=dag, lpc=lpc, tag=tag)
parts: tuple[Component, ...] = (
    reaction,
    synthesis(active, 0.02 * U / T, source="Balance assumed 1 U active ER enzyme."),
    degradation(active, 0.02 / T, source="Assume 50 T mean lifetime as for PNPLA6."),
)
# Only newly made TAG is counted. Supply PC and either DAG or PIGG activity.
start: dict[Stock, Quantity] = {active: 1 * U, tag: 0 * U}
