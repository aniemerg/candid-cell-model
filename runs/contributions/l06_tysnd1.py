"""At matched PEX7/PEX5L delivery vary free TYSND1 and compare
ACAA1 thiolysis and keto ester accumulation. Count one ACAA1 chain
from precursor through processed subunit including bound precursor.
One released targeting peptide per completed transfer. Count occupied
protease in TYSND1 totals. No branch from cytosolic precursor.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l05_catalase import peroxisome
from runs.contributions.l08_acot4 import acaa1
from runs.contributions.l08_pts2 import imported
from runs.contributions.l09_turnover import Access
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class MatrixProcessing(Component):
    source = (
        "R-HSA-9033529 Q2T9J0 PMID 22002062. Track matrix cleavage "
        "after import with one precursor per free protease unit. "
        "Assume 1 T encounter at unit pools and 1 T cleavage matching "
        "the import scale. Buffer water. Only processed ACAA1 enters "
        "the rapidly assembled thiolase inventory here. Catalytic "
        "competence of uncleaved chains is unresolved."
    )
    enzyme: Stock = reads_amount(U)
    precursor: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    mature: Stock = reads_amount(U)
    peptide: Stock = reads_amount(U)
    binding = parameter(1 / (U * T), nonnegative=True)
    turnover = parameter(1 / T, nonnegative=True)
    capture = cycle(rate=binding * enzyme * precursor,
                    per_cycle=[move(1, enzyme, held), spend(1, precursor)])
    cleave = cycle(rate=turnover * held,
                   per_cycle=[move(1, held, enzyme), form(1, mature), form(1, peptide)], publish_extent=True)


active, held, peptide = (cell.stock(peroxisome, name, U) for name in (
    "active_tysnd1", "tysnd1_pro_acaa1", "released_acaa1_pts2",
))
parts: tuple[Component, ...] = (
    MatrixProcessing(enzyme=active, precursor=imported, held=held, mature=acaa1, peptide=peptide),
    Access(pool=active).named("tysnd1_access"),
    synthesis(active, 0.05 * U / T, source="Assume full-length protease supply balances 1 U free."),
    degradation(active, 0.05 / T, source="Borrow 20 T ACAA1 lifetime, occupied sites protected."),
)
start: dict[Stock, Quantity] = {active: 1 * U, held: 0 * U, peptide: 0 * U}
