"""PRDM16 shares the pre-import H3K9 substrate and product with MECOM.

R-HSA-5634802, PMID 22939622. Use the redundant cytoplasmic function
observed in mouse embryonic fibroblasts provisionally in human cells.
Count a competent full-length PRDM16 assembly. Intrinsic specificity
is uncertain, and chromatin K4 activity (PMID 27151440) is outside
this soluble cohort. No second transport or deposition route.

Shift 1 U of free nuclear K9 into incoming H3. Compare 0 and 1 U
PRDM16 at low versus reference PRDM3. Track SETDB1 substrate entry,
direct me1 deposition and GLP recruitment. Both routes produce one
SAH per methyl group. Together they cannot exceed incoming chains.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs import protein_turnover as pt
from runs.contributions.l07_kmt2a import sam, sah
from runs.contributions.l07_mecom import incoming, marked
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class Prdm16Transfer(Component):
    source = (
        "PMID 22939622. Borrow PRDM3 dilute 0.03/(U² T) activity, "
        "rapid nucleocytosolic SAM/SAH exchange and buffered protons."
    )
    enzyme: Stock = reads_amount(U)
    bare: Stock = reads_amount(U)
    mono: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    activity = parameter(0.03 / (U * U * T), nonnegative=True)
    write = cycle(rate=activity * enzyme * bare * donor,
                  per_cycle=[move(1, bare, mono), move(1, donor, spent)],
                  publish_extent=True)


active = cell.stock(cytosol, "competent_cytosolic_prdm16", U)
start: dict[Stock, Quantity] = {active: 0 * U}
parts: tuple[Component, ...] = (
    Prdm16Transfer(enzyme=active, bare=incoming, mono=marked, donor=sam, spent=sah),
    pt.synthesis(active, 0 * U / T, source="Optional pre-import PRDM16 cohort."),
    pt.degradation(active, 0.05 / T, source="Borrow PRDM3 effective 20 T lifetime."),
)
