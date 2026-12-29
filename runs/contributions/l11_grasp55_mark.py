"""Mitotic window only. Compare retention of l11_copii cargo with
equal initial GORASP2 and varying active ERK2. Count two scaffold units
per bridge plus mobile and marked. One phosphate per marked unit.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l06_ireb2 import pair
from runs.contributions.l08_gorasp2 import mobile
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_dusp7 import active
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class MitoticScaffoldMark(Component):
    source = (
        "PMID 17081983 EGF response does not identify a direct kinase. "
        "Use PMID 11408587 ERK2 phosphorylation in mitotic cells and "
        "extracts and PMID 18385516 G2 partner release. Represent one "
        "effective mark without resolving multiple sites. Assume marked "
        "units cannot rejoin the l08_gorasp2 bridge until after this "
        "short pulse. Use cytosolic CDK1-cyclin B as a phase proxy "
        "with assumed 1 U midpoint, not a second kinase reaction. "
        "Match 1/T bridge separation at unit ERK2 and ATP with full "
        "access. Ignore reversal and turnover over this window."
    )
    kinase: Stock = reads_amount(U)
    phase: Stock = reads_amount(U)
    plain: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    transfer = parameter(1 / (U * U * T), nonnegative=True)
    mark = cycle(rate=transfer * kinase * plain * donor * phase / (1 * U + phase),
                 per_cycle=[move(1, plain, marked), move(1, donor, spent)], publish_extent=True)


marked = cell.stock(cytosol, "mitotic_phospho_gorasp2", U)
parts: tuple[Component, ...] = (
    Access(pool=mobile).named("gorasp2_bridge_or_mark"),
    MitoticScaffoldMark(kinase=active, phase=pair, plain=mobile, marked=marked, donor=atp_c, spent=adp_c),
)
start: dict[Stock, Quantity] = {marked: 0 * U}
