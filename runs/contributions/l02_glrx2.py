"""A matrix disulfide load can change cytosolic glutathione demand.

R03 Q9NS18 rows 711044–45 (IDA), GO:0015035. PMID 15347644 supports
reversible mitochondrial protein thiol exchange mediated by GLRX2.
Consider the reducing direction during a GSH pulse, starting with one
accessible intraprotein bond per tracer. Exclude mixed disulfides, reverse
oxidation and GSSG recycling. Count catalytically available GLRX2 only.
"""
from cellmodel import (
    Component, Flow, Quantity, Stock, T, U, control, cycle, flow, form, parameter,
    reads_amount, reads_flow, spend,
)
from runs.contributions.l06_cth import gsh
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class MatrixSupply(Component):
    source = (
        "doi:10.1038/s41586-021-04025-w, mammalian GSH uptake. Assume "
        "SLC25A39-dependent forward import with a permeable outer membrane. "
        "PMC11322872 summarizes GSH-dependent turnover (~15 min half-life "
        "under replete conditions). Borrow direction alone. Assume loss "
        "doubles at 1 U matrix GSH, with protease availability implicit."
    )
    cyt: Stock = reads_amount(U)
    reduced: Stock = reads_amount(U)
    carrier: Stock = reads_amount(U)
    retirement: Flow = reads_flow(U / T)
    uptake = parameter(0.5 / (U * T), nonnegative=True)
    sensitivity = parameter(1 / U, nonnegative=True)
    deliver = flow(source=cyt, target=reduced, rate=uptake * cyt * carrier, publish_total=True)
    feedback = control(target=retirement, replace=retirement.baseline * (1 + sensitivity * reduced))


class MatrixRepair(Component):
    source = (
        "Q9NS18. Two GSH contribute one reducing pair. Use an effective "
        "first-order GSH dependence assuming rapid second transfer. Choose "
        "a 1/T hazard at 1 U enzyme and 2 U GSH to resolve repair within 4 T."
    )
    active: Stock = reads_amount(U)
    reduced: Stock = reads_amount(U)
    oxidized: Stock = reads_amount(U)
    damaged: Stock = reads_amount(U)
    repaired: Stock = reads_amount(U)
    rate_constant = parameter(0.5 / (U * U * T), nonnegative=True)
    repair = cycle(
        rate=rate_constant * active * reduced * damaged,
        per_cycle=[spend(2, reduced), spend(1, damaged), form(1, oxidized), form(1, repaired)],
        publish_extent=True,
    )


carrier = cell.stock(matrix, "slc25a39", U)
enzyme = cell.stock(matrix, "active_glrx2", U)
reduced = cell.stock(matrix, "gsh", U)
oxidized = cell.stock(matrix, "gssg", U)
damaged = cell.stock(matrix, "protein_disulfides", U)
repaired = cell.stock(matrix, "protein_dithiols", U)
loss = degradation(carrier, 0.5 / T, source="Assume 2 T mean lifetime without matrix GSH.")
transport = MatrixSupply(cyt=gsh, reduced=reduced, carrier=carrier, retirement=loss.degrade)
repair = MatrixRepair(active=enzyme, reduced=reduced, oxidized=oxidized,
                      damaged=damaged, repaired=repaired)
parts: tuple[Component, ...] = (
    transport, repair, loss,
    synthesis(carrier, 0.5 * U / T, source="Synthetic insertion maintaining 1 U without GSH."),
    synthesis(enzyme, 0.1 * U / T, source="Effective active GLRX2 delivery to matrix."),
    degradation(enzyme, 0.1 / T, source="Longer assumed enzyme lifetime of 10 T."),
)
# Follow an initially empty matrix tracer cohort. Compare a cytosolic GSH
# pulse with and without added disulfides. Imported GSH equals reduced plus
# twice oxidized. Cytosolic import competes with l06_oplah cleavage.
start: dict[Stock, Quantity] = {
    carrier: 1 * U, enzyme: 1 * U, reduced: 0 * U, oxidized: 0 * U, damaged: 0 * U, repaired: 0 * U,
}
