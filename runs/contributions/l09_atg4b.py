"""R-HSA-5682377, PMID 29458288. Reconstituted mammalian ATG4 assays
distinguish fast soluble priming from slower membrane delipidation.
Assume the tracked LC3 units are LC3B-compatible. The optional precursor
counts LC3 domains, leaving the cleaved extension outside the balance.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l09_atg7 import lc3
from runs.contributions.l09_phagophore import outer, lipid
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class DualProcessing(Component):
    source = (
        "Approximate rapid competing occupancy using equal assumed "
        "1 U affinity scales. Borrow dilute ATG4C delipidation at "
        "1/(U T). Compress the reported soluble kinetic advantage to "
        "tenfold for an illustrative pulse. No isoform fractions fitted."
    )
    enzyme: Stock = reads_amount(U)
    precursor: Stock = reads_amount(U)
    conjugate: Stock = reads_amount(U)
    ready: Stock = reads_amount(U)
    lipid: Stock = reads_amount(U)
    affinity = parameter(1 * U, within=(0.001, 1000))
    priming = parameter(10 / T, nonnegative=True)
    recycling = parameter(1 / T, nonnegative=True)
    _fraction = enzyme / (affinity + enzyme + precursor + conjugate)
    prime = cycle(rate=priming * precursor * _fraction,
                  per_cycle=[spend(1, precursor), form(1, ready)])
    recover = cycle(rate=recycling * conjugate * _fraction,
                    per_cycle=[spend(1, conjugate), form(1, ready), form(1, lipid)])


enzyme = cell.stock(cytosol, "active_atg4b", U)
precursor = cell.stock(cytosol, "unprimed_lc3", U)
parts: tuple[Component, ...] = (
    DualProcessing(enzyme=enzyme, precursor=precursor, conjugate=outer, ready=lc3, lipid=lipid),
    Access(pool=outer).named("outer_lc3_pe_access"),
    synthesis(enzyme, 0.1 * U / T, source="Assume supply equal to active ATG4C."),
    degradation(enzyme, 0.1 / T, source="Borrow ATG4C 10 T mean lifetime."),
)
start: dict[Stock, Quantity] = {enzyme: 1 * U, precursor: 0 * U}
