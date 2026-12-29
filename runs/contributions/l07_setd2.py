"""Co-transcriptional K36 trimethylation changes DNMT docking.

R-HSA-5638141, PMID 16118227. Precursor K37 corresponds to mature
K36. PMID 15798214 motivates SRI recognition of phosphorylated Pol II.
Use labelled productive Ser2 repeats as a proxy for the compatible
CTD subset, assuming accompanying phosphorylation and rapid encounters.
Labels remain with Pol II. No CDK13-specific biochemical dependence,
no methyl transfer on free H3 and no extra transcript production.

At equal productive Pol II and K36me2 compare 0 and 0.5 U full-length
SETD2. Follow DNMT3B versus DNMT3A recruitment as existing KDM4A
returns me3 to me2. Gross cycling spends SAM even with unchanged me3.
Each forward extent exchanges one me2 for me3 and one SAM for SAH.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs import protein_turnover as pt
from runs.contributions.l07_cdk13 import labelled
from runs.contributions.l07_kdm4a import me2, me3
from runs.contributions.l07_kmt2a import sam, sah
from runs.nuclear_inventory import cell, nucleus


class Setd2Completion(Component):
    source = (
        "Assume independent saturable encounters with CTD, me2 and SAM. "
        "Borrow NSD1 1 U half-scales and 0.5/T capacity. Protons buffered."
    )
    enzyme: Stock = reads_amount(U)
    ctd: Stock = reads_amount(U)
    di: Stock = reads_amount(U)
    tri: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    capacity = parameter(0.5 / T, nonnegative=True)
    transfer = cycle(
        rate=capacity * enzyme * ctd / (1 * U + ctd) * di / (1 * U + di)
        * donor / (1 * U + donor),
        per_cycle=[move(1, di, tri), move(1, donor, spent)], publish_extent=True,
    )


active = cell.stock(nucleus, "active_full_length_setd2", U)
start: dict[Stock, Quantity] = {active: 0 * U}
parts: tuple[Component, ...] = (
    Setd2Completion(enzyme=active, ctd=labelled, di=me2, tri=me3, donor=sam, spent=sah),
    pt.synthesis(active, 0 * U / T, source="Optional productive Pol II-associated SETD2 cohort."),
    pt.degradation(active, 0.1 / T, source="Borrow NSD1 10 T lifetime."),
)
