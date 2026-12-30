"""Q9Y305 RHEA:40111. Choose matrix-accessible ACOT9 acting
on unbranched C4. PMID 23864032 reports inhibition by NADH and
CoA in mouse work. Use their direction only for this substrate.
Assume buffered water and protons.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs import expression_sources
from runs.contributions.l03_acads import butyryl
from runs.contributions.l03_acsm6 import acid
from runs.contributions.l03_oxidation import nadh
from runs.contributions.l03_pdk4 import coa
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class ButyrateRelease(Component):
    source = (
        "Assume independent inhibitory responses at one U each. "
        "Borrow ACSM6 unit C4 turnover scale without inhibitors."
    )
    enzyme: Stock = reads_amount(U)
    thioester: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    reduced: Stock = reads_amount(U)
    acid: Stock = reads_amount(U)
    k = parameter(1 / (U * T), nonnegative=True)
    _fraction = (1 * U * U) / ((1 * U + free) * (1 * U + reduced))
    hydrolyze = cycle(rate=k * enzyme * thioester * _fraction,
                      per_cycle=[move(1, thioester, acid), form(1, free)], publish_extent=True)


active = cell.stock(matrix, "active_acot9", U)
# Niu PMID 35579278 EV2 Tab3 row 10280 median 220000 total copies
# per primary hepatocyte (n=3). Ploidy, partition and active U unknown.
# Mathieson PMID 29449567 Data 2 row 66, nondividing hepatocytes
# mean of 73.841 and 72.153 h, with local 10 min/T.
loss = 0.693147 / (72.997 * 6 * T)
parts: tuple[Component, ...] = (
    ButyrateRelease(enzyme=active, thioester=butyryl, free=coa, reduced=nadh, acid=acid),
    Access(pool=butyryl).named("matrix_butyryl_access"),
    synthesis(active, loss * (1 * U), source="Balance normalized ACOT9 sites."),
    degradation(active, loss, source="Hepatocyte half-life proxy above."),
)
# Vary ACOT9 at equal C4 and follow ACADS electron delivery.
# With ACSM6 each complete return preserves C4 and total CoA
# while converting one ATP into AMP and PPi.
start: dict[Stock, Quantity] = {active: 1 * U}


# ACOT9 (UniProt Q9Y305, RHEA:40111) supplies the matrix pool read by ButyrateRelease.
# Combine matrix entry and maturation into one effective transit. Count each completed chain
# once after any delivery steps.
# Resolve a positive source through expression_sources.DETAILED. Keep the original loss.
expression_birth = expression_sources.replace_supply(
    parts, "ACOT9", active, route="matrix", existing_message=True,
)
parts = expression_birth.parts
start.update(expression_birth.start)
