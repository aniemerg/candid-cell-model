"""Compare TRMT11 activity at equal SAM import and track METTL8 extent.
Count unmodified plus marked Trp tRNA and matrix SAM plus SAH. Carrier
exchange replaces one SAH per incoming SAM, so matrix donor loss equals
total methylation extents less import. No assumed decoding penalty.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, proportional, reads_amount, share
from runs.contributions.l03_mettl8 import sam, sah
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class MatrixG10Methylation(Component):
    source = (
        "Q7Z4G4 GO:0160102. PMID 42689413 human mitochondrial tRNA "
        "m2G10 mapping and TRMT11 crosslinking support a Trp target and "
        "TRMT112 dependence. Count one methyl per G10. Restrict to free "
        "Trp tRNA. Borrow METTL8 effective 1/(U^2 T), assume 2/T donor access."
    )
    enzyme: Stock = reads_amount(U)
    bare: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    activity = parameter(1 / (U * U * T), nonnegative=True)
    limit = parameter(2 / T, nonnegative=True)
    access = share(donor, capacity=limit * donor, grant=proportional)
    transfer = cycle(rate=activity * enzyme * bare * donor,
                     per_cycle=[move(1, bare, marked), move(1, donor, spent)],
                     publish_extent=True)


active = cell.stock(matrix, "active_trmt11_trmt112", U)
bare = cell.stock(matrix, "trna_trp", U)
marked = cell.stock(matrix, "trna_trp_m2g10", U)
parts: tuple[Component, ...] = (
    MatrixG10Methylation(enzyme=active, bare=bare, marked=marked, donor=sam, spent=sah),
    synthesis(active, 0.05 * U / T, source="Assume balanced import and assembly of 1 U complex."),
    degradation(active, 0.05 / T, source="Borrow METTL8 illustrative 20 T lifetime."),
)
# Match the METTL8 immature pulse for competition at equal initial RNA.
start: dict[Stock, Quantity] = {active: 1 * U, bare: 1 * U, marked: 0 * U}
