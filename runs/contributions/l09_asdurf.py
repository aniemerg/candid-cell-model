"""Explicit ASDURF incorporation before access to the PFDN2/PFDN6 set.

R03 L0R819 row 10447 IPI and PMID 31738558 human interaction proteomics
support ASDURF in the six-member prefoldin-like module. Exclude the two
shared subunits from both incoming and completed complements. Bind ASDURF
to one set of remaining partners as a bookkeeping step. Actual assembly
order and dependence of individual clients on ASDURF remain unresolved.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l02_paq import alternative
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class Complementation(Component):
    source = (
        "L0R819 GO:1990062. Assume one ASDURF per completed complement "
        "and stable incorporation over 4 T as in l02_paq. Borrow its "
        "synthetic 1 T association time at 1 U partner abundance."
    )
    subunit: Stock = reads_amount(U)
    partners: Stock = reads_amount(U)
    complete: Stock = reads_amount(U)
    association = parameter(1 / (U * T), nonnegative=True)
    join = cycle(rate=association * subunit * partners,
                 per_cycle=[spend(1, subunit), spend(1, partners), form(1, complete)],
                 publish_extent=True)


asdurf = cell.stock(cytosol, "free_asdurf", U)
partners = cell.stock(cytosol, "paq_complement_missing_asdurf", U)
incorporation = Complementation(subunit=asdurf, partners=partners, complete=alternative)
parts: tuple[Component, ...] = (
    incorporation, Access(pool=asdurf).named("asdurf_access"),
    synthesis(asdurf, 0.05 * U / T, source="Effective uORF translation maintaining 0.5 U free."),
    degradation(asdurf, 0.1 / T, source="Assume 10 T lifetime before binding."),
)
# To isolate supply, start with partners, shared sets and U5 precursors
# but no complete complements. Join extent plus partners recovers the
# partner pulse. Preassembled complements already include their ASDURF.
start: dict[Stock, Quantity] = {asdurf: 0.5 * U, partners: 0 * U}
