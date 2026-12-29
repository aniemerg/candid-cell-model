"""Q9UGH3 RHEA:69883. Human SVCT2 expression PMID 10471399
and kinetic model PMID 17012227. Two Na per reduced ascorbate,
Na-ascorbate-Na binding order. Divalent activation affects maximum
velocity. Represent the sodium effect through apparent affinity
only. Do not infer electrical current from bookkeeping charges.

Compare SVCT1 and SVCT2 at equal vitamin supply and varying external
Mg. Track sodium pump demand and reduced ascorbate together with
GSTO2 production. No consumption of regulatory Ca or Mg.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l07_slc41a1 import mg_out
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_nak import sodium_in, sodium_out
from runs.contributions.l11_pkd1l3 import bath
from runs.contributions.l11_svct1 import outside, inside
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class DivalentActivation(Component):
    source = (
        "Effective two-Na affinity shift, no explicit intermediates. "
        "Borrow 3 U Na scale and 1/T turnover from SVCT1. Assume "
        "0.25 U vitamin midpoint at high Na and equivalent Ca and Mg "
        "activation at 1 U. Restrict to inward drive."
    )
    carrier: Stock = reads_amount(U)
    reduced: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    no: Stock = reads_amount(U)
    ni: Stock = reads_amount(U)
    mg: Stock = reads_amount(U)
    ca: Stock = reads_amount(U)
    turnover = parameter(1 / T, nonnegative=True)
    half = parameter(0.25 * U, within=(0.001, 1000))
    _available = carrier * (mg + ca) / (1 * U + mg + ca)
    _weight = reduced * no * no
    _saturation = _weight / (_weight + half * (no * no + 9 * U * U))
    uptake = cycle(rate=turnover * _available * _saturation,
                   per_cycle=[move(1, reduced, product), move(2, no, ni)], publish_extent=True)


active = cell.stock(cytosol, "surface_svct2", U)
route = DivalentActivation(carrier=active, reduced=outside, product=inside, no=sodium_out,
                           ni=sodium_in, mg=mg_out, ca=bath)
parts: tuple[Component, ...] = (
    route, Access(pool=outside).named("outside_ascorbate_access"),
    synthesis(active, 0 * U / T, source="Optional competent SVCT2 cohort."),
    degradation(active, 0.1 / T, source="Borrow SVCT1 10 T lifetime."),
)
start: dict[Stock, Quantity] = {active: 0 * U}
