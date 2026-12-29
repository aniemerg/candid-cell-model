"""OmniPath Q9Y2H1-O75385. PMID 35670107, mammalian
nutrient stress. Track the S495-dependent arm. Take the optional
active STK38L cohort as already competent, absorbing upstream
activation. No basal TRIM27 assignment. Retain the existing ULK1
supply and terminal proteasome service in l09_ulk and l09_nedd4l.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l09_nedd4l import kinase, donor, tagged, Tagging
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l10_nak import phosphate_c
from runs.contributions.l12_stk38l import kinase as ndr2
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class TurnoverPriming(Component):
    source = (
        "Assume exposed active ULK1 becomes reserved for disposal "
        "on phosphorylation. Use 1 T unit-input transfer from "
        "l09_ulk and 2 T mean escape by excess phosphatases. "
        "After commitment count the additional phosphate within "
        "the tagged and peptide pools. Borrow one effective K48 "
        "package per ULK1 from l09_nedd4l."
    )
    enzyme: Stock = reads_amount(U)
    client: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    activity = parameter(1 / (U * U * T), nonnegative=True)
    reset = parameter(0.5 / T, nonnegative=True)
    mark = cycle(rate=activity * enzyme * client * atp,
                 per_cycle=[move(1, client, marked), move(1, atp, adp)], publish_extent=True)
    recover = cycle(rate=reset * marked,
                    per_cycle=[move(1, marked, client), form(1, pi)])


marked = cell.stock(cytosol, "ulk1_s495p", U)
ligase = cell.stock(cytosol, "active_trim27", U)
parts: tuple[Component, ...] = (
    TurnoverPriming(enzyme=ndr2, client=kinase, marked=marked, atp=atp_c, adp=adp_c, pi=phosphate_c),
    Tagging(ligase=ligase, donor=donor, client=marked, tagged=tagged).named("trim27_ulk1"),
    Access(pool=marked).named("ulk1_s495p_access"),
    synthesis(ligase, 0 * U / T, source="Optional matched TRIM27 pulse."),
    degradation(ligase, 0.1 / T, source="Borrow 10 T NEDD4L lifetime."),
)
start: dict[Stock, Quantity] = {marked: 0 * U, ligase: 0 * U}
