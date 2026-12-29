"""MAR01855. PMID 8132774 reports apparent human NTCP
taurocholate Km 6 µM in oocytes. Use the OATP1B1 sinusoidal
scale 1 µM/U. doi:10.1152/physrev.00027.2002 supports two Na
per bile salt, correcting the single sodium in this reconstruction.

For an optional hepatocyte pulse vary basolateral NTCP at fixed
OATP1B1, BSEP and ABCA8. Compare canalicular secretion, bicarbonate
return and Na pump demand. Track taurocholate independently in
sinusoidal, cytosolic and canalicular pools, with two sodium entering
per NTCP event. No direct ATP debit assigned to symport.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l08_oatp1b1 import tca, tca_in
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_nak import sodium_in, sodium_out
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class HepaticBileSymport(Component):
    source = (
        "Assume maintained inward electrical drive, 3 U Na midpoint "
        "and Hill slope two as for NaDC3, with OATP1B1-like 1/T "
        "saturated turnover. No voltage or pH feedback."
    )
    carrier: Stock = reads_amount(U)
    ni: Stock = reads_amount(U)
    no: Stock = reads_amount(U)
    ti: Stock = reads_amount(U)
    to: Stock = reads_amount(U)
    half = parameter(6 * U, within=(0.001, 1000))
    turnover = parameter(1 / T, nonnegative=True)
    _capacity = turnover * carrier * no * no / (9 * U * U + no * no) / (1 + to / half)
    uptake = cycle(rate=_capacity * to / half,
                   per_cycle=[move(1, to, ti), move(2, no, ni)], publish_extent=True)


active = cell.stock(cytosol, "sinusoidal_slc10a1_sites", U)
parts: tuple[Component, ...] = (
    HepaticBileSymport(carrier=active, ni=sodium_in, no=sodium_out, ti=tca, to=tca_in),
    Access(pool=tca_in).named("sinusoidal_taurocholate_access"),
    synthesis(active, 0 * U / T, source="Conditional hepatocyte NTCP delivery."),
    degradation(active, 0.1 / T, source="Borrow OATP1B1 10 T residence."),
)
start: dict[Stock, Quantity] = {active: 0 * U}
