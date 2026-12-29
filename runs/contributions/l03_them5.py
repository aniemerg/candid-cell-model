"""R-HSA-5690066, Q8N1Q8, PMID 22586271. Choose matrix THEM5
and cis-9,12 C18:2. Use reported in vitro Km 4.2 micromolar at
the same local 1 micromolar/U scale as l03_linoleate ACAD9.
Keep released linoleate separate from the cytosolic acid. No
assumption of subsequent cardiolipin incorporation.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l03_linoleate import c18
from runs.contributions.l03_pdk4 import coa
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation


class LinoleoylHydrolysis(Component):
    source = (
        "Assume buffered water and protons. Count active site equivalents. "
        "At low substrate choose a slope close to ACAD9 at unit acceptor "
        "by assuming 1/T saturated turnover. Omit other acyl substrates."
    )
    enzyme: Stock = reads_amount(U)
    ester: Stock = reads_amount(U)
    acid: Stock = reads_amount(U)
    thiol: Stock = reads_amount(U)
    km = parameter(4.2 * U, within=(0.001, 1000))
    k = parameter(1 / T, nonnegative=True)
    hydrolyze = cycle(rate=k * enzyme * ester / (km + ester),
                      per_cycle=[move(1, ester, acid), form(1, thiol)], publish_extent=True)


active = cell.stock(matrix, "active_them5_sites", U)
acid = cell.stock(matrix, "linoleate", U)
parts: tuple[Component, ...] = (
    LinoleoylHydrolysis(enzyme=active, ester=c18, acid=acid, thiol=coa),
    degradation(active, 0.05 / T, source="Borrow ACOT2 lifetime for a finite mature pulse."),
)
# At fixed CPT2 input compare ETF reduction with and without THEM5.
# Every new acid retains 18 carbons and returns one CoA for thiolysis.
start: dict[Stock, Quantity] = {active: 0 * U, acid: 0 * U}
