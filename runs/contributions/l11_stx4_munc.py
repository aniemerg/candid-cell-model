"""Adipocyte-like pulse. At equal receptor activation compare Munc18c
release with and without Tyr521 transfer. Track new SNAP23 pairs and
GLUT4 fusion. Count locked units in both STX4 and STXBP3 inventories
and one ATP-derived phosphate per released marked Munc18c.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l06_insr import active
from runs.contributions.l08_vamp5 import syntaxin
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class MuncRelease(Component):
    source = (
        "Q12846. PMIDs 21444687 and 24469400, 3T3-L1 adipocytes and "
        "in vitro INSR phosphorylation of Munc18c Tyr521. Project onto "
        "human STX4 assuming permissive Tyr219 status and one inhibitory "
        "complex that releases STX4 on modification. Omit positive SM "
        "scaffolding and mark removal in this short pulse. Use Synip "
        "association, dissociation and unit-input transfer estimates for "
        "comparison. Keep optional finite Munc18c cohort. Hepatocyte "
        "STX4 half-lives 74.076/71.233 h (PMID 29449567 Data 2 row "
        "4678) do not calibrate adipocyte free STX4 residence in T."
    )
    target: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    modified: Stock = reads_amount(U)
    kinase: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    on = parameter(2 / (U * T), nonnegative=True)
    off = parameter(1 / T, nonnegative=True)
    transfer = parameter(1 / (U * U * T), nonnegative=True)
    bind = cycle(rate=on * target * free, per_cycle=[move(1, free, bound), spend(1, target)])
    release = cycle(rate=off * bound, per_cycle=[move(1, bound, free), form(1, target)])
    phosphorylate = cycle(
        rate=transfer * kinase * bound * atp,
        per_cycle=[move(1, bound, modified), form(1, target), move(1, atp, adp)],
        publish_extent=True,
    )


free = cell.stock(cytosol, "free_munc18c", U)
bound = cell.stock(cytosol, "stx4_munc18c", U)
modified = cell.stock(cytosol, "munc18c_p_y521", U)
parts: tuple[Component, ...] = (
    Access(pool=bound).named("stx4_munc18c_access"),
    MuncRelease(target=syntaxin, free=free, bound=bound, modified=modified,
                kinase=active, atp=atp_c, adp=adp_c),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (free, bound, modified)}
