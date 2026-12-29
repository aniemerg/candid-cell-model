"""PDPR changes magnesium sensitivity in a short PDP1 pulse.

R03 Q8NCN5 rows 551375 (matrix) and 551376 (complex membership, NAS).
Assume the calcium-sensitive catalytic partner is PDP1 (PMID 9651365).
Leave the existing PDP2 route separate. PMID 8643510, purified bovine
PDP, measured apparent Mg Km about 0.35 mM free and 1.6 mM with PDPR.
Borrow both for a human sensitivity comparison with matrix calcium feedback
and no polyamine modulation. Map 1 U Mg locally to 1 mM. Assume rapid
Mg exchange without appreciable depletion and equal saturated turnover.
"""

from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, form, parameter, proportional, reads_amount, share, spend,
)
from runs.contributions.l03_pdk4 import pdc, phosphorylated
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_respiration import phosphate
from runs.contributions.l03_uniporter import matrix_calcium
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell


def calcium_response(calcium):
    # OPM-Q9P0J1-P08559, PMC1994205, doi:10.1046/j.1432-1033.2003.03468.x.
    # Ca promotes PDP1 recruitment to lipoylated DLAT L2. All
    # phosphorylated units here retain this arm. Assume 20% basal
    # activity and 1 U effective midpoint using matrix MCU output
    # as proxy for free calcium. Ignore Ca depletion by docking.
    return 0.2 + 0.8 * calcium / (1 * U + calcium)


class PDP1Regulation(Component):
    source = (
        "One catalytic and one regulatory chain per heterodimer. Assume "
        "a 1 T binding time at 1 U partner and 2 T mean residence. "
        "Hold both protein totals fixed over this binding pulse. "
        "Use PDP2's illustrative saturated recovery scale and one Pi "
        "per restored PDC, with proportional sharing above 2 pools/T."
    )
    catalytic: Stock = reads_amount(U)
    regulator: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    mg: Stock = reads_amount(U)
    calcium: Stock = reads_amount(U)
    inactive: Stock = reads_amount(U)
    restored: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    binding = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    k_free = parameter(0.35 * U)
    k_bound = parameter(1.6 * U)
    activity = parameter(0.693 / (U * T), nonnegative=True)
    ceiling = parameter(2 / T, nonnegative=True)
    allocation = share(inactive, capacity=ceiling * inactive, grant=proportional)
    bind = cycle(rate=binding * catalytic * regulator,
                 per_cycle=[spend(1, catalytic), spend(1, regulator), form(1, bound)])
    unbind = cycle(rate=release * bound,
                   per_cycle=[spend(1, bound), form(1, catalytic), form(1, regulator)])
    _competent = catalytic * mg / (mg + k_free) + bound * mg / (mg + k_bound)
    recover = cycle(
        rate=activity * calcium_response(calcium) * _competent * inactive,
        per_cycle=[spend(1, inactive), form(1, restored), form(1, pi)],
        publish_extent=True,
    )


pdp1 = cell.stock(matrix, "free_pdp1", U)
pdpr = cell.stock(matrix, "free_pdpr", U)
complex_pool = cell.stock(matrix, "pdp1_pdpr", U)
mg = cell.stock(matrix, "free_magnesium", U)
regulation = PDP1Regulation(catalytic=pdp1, regulator=pdpr, bound=complex_pool,
                            mg=mg, calcium=matrix_calcium, inactive=phosphorylated, restored=pdc, pi=phosphate)
# Carriers and metal-loading enzymes draw the same free magnesium.
parts: tuple[Component, ...] = (
    regulation, Access(pool=mg).named("matrix_free_magnesium_access"),
    # Heterodimer formation above and the ACAT1 acetyl transfer in
    # l03b_acat1_pdp1 both draw on free PDP1, so the owner carries one
    # allocation policy for it.
    Access(pool=pdp1).named("free_pdp1_access"),
)
# Add 1 U PDP1 and compare 0 versus 1 U PDPR at the same Mg input.
start: dict[Stock, Quantity] = {pdp1: 0 * U, pdpr: 0 * U, complex_pool: 0 * U, mg: 1 * U}
