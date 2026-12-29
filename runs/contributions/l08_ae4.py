"""Q96Q91 RHEA:72739. Conditional basolateral exocrine AE4.
PMID 27114614 supports electroneutral chloride exchange with
Na and bicarbonate and reports activity with K substitution.
Transfer the same effective two bicarbonates per cation to the
K mode. No choice of carbonate versus bicarbonate binding.

Compare CAD substrate and Na/K pump demand under opposing Na and K
gradients. One inward Na cycle and one outward K cycle can exchange
cations without net Cl or bicarbonate movement. Count each ion on
both sides. No secretion, voltage or pH prediction.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l08_ndcbe import bicarbonate, outside, chloride_in, chloride_out, sodium_in, sodium_out
from runs.contributions.l10_nak import potassium_in, potassium_out
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class AeFour(Component):
    source = (
        "Use NDCBE reversible loaded-state kinetics in equal volumes. "
        "Assume equal 3 U cation scales and shared limiting turnover "
        "across Na and K. Keep 3 U Cl and 1 U base reference scales."
    )
    carrier: Stock = reads_amount(U)
    ni: Stock = reads_amount(U)
    no: Stock = reads_amount(U)
    ki: Stock = reads_amount(U)
    ko: Stock = reads_amount(U)
    ci: Stock = reads_amount(U)
    co: Stock = reads_amount(U)
    bi: Stock = reads_amount(U)
    bo: Stock = reads_amount(U)
    turnover = parameter(1 / T, nonnegative=True)
    _in = ci / (3 * U) * bo / (1 * U) * bo / (1 * U)
    _out = co / (3 * U) * bi / (1 * U) * bi / (1 * U)
    _load = ((no + ko) * _in + (ni + ki) * _out) / (3 * U)
    _rate = turnover * carrier / (1 + _load) / (3 * U)
    sodium_in = cycle(rate=_rate * no * _in,
                      per_cycle=[move(1, no, ni), move(2, bo, bi), move(1, ci, co)], publish_extent=True)
    sodium_out = cycle(rate=_rate * ni * _out,
                       per_cycle=[move(1, ni, no), move(2, bi, bo), move(1, co, ci)], publish_extent=True)
    potassium_in = cycle(rate=_rate * ko * _in,
                         per_cycle=[move(1, ko, ki), move(2, bo, bi), move(1, ci, co)], publish_extent=True)
    potassium_out = cycle(rate=_rate * ki * _out,
                          per_cycle=[move(1, ki, ko), move(2, bi, bo), move(1, co, ci)], publish_extent=True)


active = cell.stock(cytosol, "basolateral_ae4", U)
route = AeFour(carrier=active, ni=sodium_in, no=sodium_out, ki=potassium_in, ko=potassium_out,
               ci=chloride_in, co=chloride_out, bi=bicarbonate, bo=outside)
parts: tuple[Component, ...] = (
    route,
    synthesis(active, 0 * U / T, source="Optional mature basolateral pulse."),
    degradation(active, 0.1 / T, source="Borrow NDCBE mean residence of 10 T."),
)
start: dict[Stock, Quantity] = {active: 0 * U}
