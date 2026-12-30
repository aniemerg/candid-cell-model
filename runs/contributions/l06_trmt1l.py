"""Compare RTCB-supplied Tyr carriers with equal nuclear methyl donor
and varying TRMT1L. Include modified nuclear tRNA in the total. Count
two SAH for each carrier marked before its export to the YARS1 pool.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, move, parameter, proportional, reads_amount, share
from runs.contributions.l05_dtd1 import free
from runs.contributions.l07_kmt2a import sam, sah
from runs.contributions.l07_rtcb import joined, reaction
from runs.nuclear_inventory import cell, nucleus
from runs import expression_sources
from runs.protein_turnover import degradation


class TyrDimethylation(Component):
    source = (
        "Q7Z2T5 RHEA:83895 and PMID 39786990 distinguish TRMT1L-dependent "
        "dimethylation at G27 of tRNA-Tyr from TRMT1 activity. Assume "
        "access after ligation in the nucleus. Pool two methyl transfers "
        "at 1/T per client at 4 U SAM and 1 U enzyme. Compete with "
        "ordinary export under 2/T access. Borrow the same RTCB export "
        "time for both forms. Omit longer-term stability effects and "
        "noncatalytic roles, merging carrier identities after export."
    )
    enzyme: Stock = reads_amount(U)
    unmarked: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    exported: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    ceiling = parameter(2 / T, nonnegative=True)
    access = share(unmarked, capacity=ceiling * unmarked, grant=proportional)
    activity = parameter(0.25 / (U * U * T), nonnegative=True)
    methylate = cycle(rate=activity * enzyme * unmarked * donor,
                      per_cycle=[move(1, unmarked, marked), move(2, donor, spent)], publish_extent=True)
    export = flow(source=marked, target=exported, rate=reaction.transport * marked, publish_total=True)


active = cell.stock(nucleus, "active_trmt1l", U)
marked = cell.stock(nucleus, "tyr_trna_dimethyl_g27", U)
processing = TyrDimethylation(enzyme=active, unmarked=joined, marked=marked,
                              exported=free, donor=sam, spent=sah)
# TRMT1L (UniProt Q7Z2T5, RHEA:83895) supplies the nucleus pool read by TyrDimethylation.
# Combine folding and nuclear delivery into one effective transit. Assume one available site
# per mature chain, with any partners permissive.
# The empty message cohort replaces the optional zero supply. The initial protein is
# unchanged.
expression_birth = expression_sources.supply(
    "TRMT1L", active, 0 * U / T,
    source='Optional nuclear TRMT1L cohort.',
    route="nuclear", existing_message=True,
)
loss = degradation(active, 0.1 / T, source="Borrow RTCB 10 T mean lifetime.")
parts: tuple[Component, ...] = (processing, *expression_birth.parts, loss)
start: dict[Stock, Quantity] = {active: 0 * U, marked: 0 * U}
start.update(expression_birth.start)
