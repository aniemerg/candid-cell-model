"""Conditional D-loop workload competes with DUS1L for reducing equivalents.

R03 O95620 GO:0102266/7, row 89907 ISS. Yeast cytoplasmic tRNA
mapping (PMID 14970222) assigns positions 20a and 20b to Dus4p.
Use this as a human homology hypothesis. Model an optional cohort with
one eligible position left, without specifying an isoacceptor or
requiring this modification for charging. NADPH use and cytosolic
access are assumptions based on the DUS1L model (PMID 39354220).
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs import expression_sources
from runs.contributions.l05_txnrd1 import nadp, nadph
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class DLoopReduction(Component):
    source = (
        "Borrow DUS1L single-site 1/T demand at 0.25 U enzyme and 1 U "
        "NADPH. Assume retained flavin and buffered proton supply."
    )
    active: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    waiting: Stock = reads_amount(U)
    reduced: Stock = reads_amount(U)
    activity = parameter(4 / (U * U * T), nonnegative=True)
    process = cycle(
        rate=activity * active * donor * waiting,
        per_cycle=[move(1, waiting, reduced), move(1, donor, spent)], publish_extent=True,
    )


active = cell.stock(cytosol, "active_dus4l", U)
waiting = cell.stock(cytosol, "trna_pending_d20a_or_d20b", U)
reduced = cell.stock(cytosol, "trna_completed_d20a_or_d20b", U)
reaction = DLoopReduction(active=active, waiting=waiting, reduced=reduced, donor=nadph, spent=nadp)
parts: tuple[Component, ...] = (
    reaction,
    synthesis(active, 0.025 * U / T, source="Match DUS1L illustrative steady supply."),
    degradation(active, 0.1 / T, source="Assume 10 T active lifetime as for DUS1L."),
)
# At fixed positive DUS1L pulse compare its initial + single backlog
# with and without a matching DUS4L pulse. Waiting + reduced is fixed.
start: dict[Stock, Quantity] = {active: 0.25 * U, waiting: 0 * U, reduced: 0 * U}


# DUS4L (UniProt O95620, RHEA:53344) supplies the cytosol pool read by DLoopReduction.
# Delay cytosolic competence by one effective folding step. Count each completed chain once
# after any delivery steps.
# Resolve a positive source through expression_sources.DETAILED. Keep the original loss.
expression_birth = expression_sources.replace_supply(
    parts, "DUS4L", active, route="folding", existing_message=True,
)
parts = expression_birth.parts
start.update(expression_birth.start)
