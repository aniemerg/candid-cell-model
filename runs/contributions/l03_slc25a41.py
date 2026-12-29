"""Q8N5S1 RHEA:65840. Infer calcium independence from mouse
SCaMC-3L (PMID 18928449). Tissue expression and extrapolation
to human uncertain. Select initial MgATP import with available
matrix hydrogenphosphate, excluding ADP and reverse exchange.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l03_pdpr import mg
from runs.contributions.l07_slc41a1 import mg_in
from runs.contributions.l10_exchange import atp_c, atp_m
from runs.contributions.l10_nak import phosphate_c
from runs.contributions.l10_respiration import phosphate
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class IndependentExchange(Component):
    source = (
        "Borrow APC1 apparent MgATP and Pi midpoints 0.2 and 1.64 mM "
        "(PMID 15123600) at local 1 mM/U and same bounded MgATP "
        "estimate. Assume rapid outer membrane equilibration and "
        "one exchange/T at saturation for comparison."
    )
    carrier: Stock = reads_amount(U)
    mg_c: Stock = reads_amount(U)
    mg_m: Stock = reads_amount(U)
    atp_c: Stock = reads_amount(U)
    atp_m: Stock = reads_amount(U)
    pi_c: Stock = reads_amount(U)
    pi_m: Stock = reads_amount(U)
    k = parameter(1 / T, nonnegative=True)
    _pair = mg_c * atp_c / (1 * U + mg_c + atp_c)
    swap = cycle(rate=k * carrier * _pair / (0.2 * U + _pair) * pi_m / (1.64 * U + pi_m),
                 per_cycle=[move(1, mg_c, mg_m), move(1, atp_c, atp_m), move(1, pi_m, pi_c)],
                 publish_extent=True)


active = cell.stock(matrix, "active_slc25a41", U)
parts: tuple[Component, ...] = (
    IndependentExchange(carrier=active, mg_c=mg_in, mg_m=mg, atp_c=atp_c,
                        atp_m=atp_m, pi_c=phosphate_c, pi_m=phosphate),
    synthesis(active, 0 * U / T, source="Optional inserted cohort."),
    degradation(active, 0.05 / T, source="Borrow illustrative 20 T APC2 lifetime."),
)
# At low external calcium vary this carrier and compare PDPR
# magnesium supply. Each MgATP enters against one divalent Pi.
start: dict[Stock, Quantity] = {active: 0 * U}
