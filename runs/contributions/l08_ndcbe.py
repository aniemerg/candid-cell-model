"""Q2Y0W8 isoform 1, RHEA:72739. Human NDCBE variants in
oocytes, PMID 18577713. Use two base equivalents per sodium
and one opposite chloride. No assignment of bicarbonate versus
carbonate binding or extrapolation of variant expression differences.

At fixed AE3 and sodium gradient compare KCC2 chloride transport
and pump demand with NDCBE present. One forward NDCBE plus one
Cl-inward AE3 event gives one net sodium and one net base entering
with no net chloride change. No pH or voltage prediction.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l02_slc4a7 import outside
from runs.contributions.l06_slc6a14 import chloride_in, chloride_out
from runs.contributions.l10_nak import sodium_in, sodium_out
from runs.contributions.l11_aqp6 import bicarbonate
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class SodiumDrivenExchange(Component):
    source = (
        "Assume ideal equal volumes and symmetric competition between "
        "loaded orientations. Use 3 U Na and Cl and 1 U base reference "
        "amounts, with 1/T limiting turnover as for NBCn1-scale exchange. "
        "Omit partially loaded states and uncoupled isotope exchange."
    )
    carrier: Stock = reads_amount(U)
    ni: Stock = reads_amount(U)
    no: Stock = reads_amount(U)
    ci: Stock = reads_amount(U)
    co: Stock = reads_amount(U)
    bi: Stock = reads_amount(U)
    bo: Stock = reads_amount(U)
    turnover = parameter(1 / T, nonnegative=True)
    _forward = (no / (3 * U)) * (ci / (3 * U)) * (bo / (1 * U)) * (bo / (1 * U))
    _reverse = (ni / (3 * U)) * (co / (3 * U)) * (bi / (1 * U)) * (bi / (1 * U))
    _rate = turnover * carrier / (1 + _forward + _reverse)
    uptake = cycle(rate=_rate * _forward,
                   per_cycle=[move(1, no, ni), move(2, bo, bi), move(1, ci, co)], publish_extent=True)
    reversal = cycle(rate=_rate * _reverse,
                     per_cycle=[move(1, ni, no), move(2, bi, bo), move(1, co, ci)], publish_extent=True)


active = cell.stock(cytosol, "surface_ndcbe_isoform1", U)
route = SodiumDrivenExchange(carrier=active, ni=sodium_in, no=sodium_out,
                             ci=chloride_in, co=chloride_out, bi=bicarbonate, bo=outside)
parts: tuple[Component, ...] = (
    route,
    synthesis(active, 0 * U / T, source="Optional NDCBE surface pulse."),
    degradation(active, 0.1 / T, source="Borrow NBCn1 10 T lifetime."),
)
start: dict[Stock, Quantity] = {active: 0 * U}
