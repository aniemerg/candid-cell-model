"""O00337 RHEA:69887. PMC1665023 recombinant hCNT1 oocyte
currents support ordered sodium-first binding, uridine and thymidine
transport, and 1:1 sodium coupling measured with uridine. Extend
that coupling to thymidine and omit other substrates in this pulse.

Compare UCK1 and TK1 salvage at fixed external uridine and dTMP,
varying CNT1 versus CNT3. Sodium gain from uptake equals CNT1
extent plus twice CNT3 extent summed over both nucleosides.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l09_turnover import Access
from runs.contributions.l09_uck1 import uridine
from runs.contributions.l10_nak import sodium_in, sodium_out
from runs.contributions.l10_nt5e import dt
from runs.contributions.l11_cnt3 import inside, bath
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class ApicalPyrimidines(Component):
    source = (
        "Assume rapid equilibrium with empty, Na-bound and two fully "
        "loaded states. Borrow CNT3 scales 1 U Na, roughly 0.02 U "
        "nucleoside at 1 mM/U, and 1/T saturated turnover solely for "
        "comparison. Assume short inward drive with fixed voltage."
    )
    carrier: Stock = reads_amount(U)
    no: Stock = reads_amount(U)
    ni: Stock = reads_amount(U)
    uo: Stock = reads_amount(U)
    ui: Stock = reads_amount(U)
    to: Stock = reads_amount(U)
    ti: Stock = reads_amount(U)
    turnover = parameter(1 / T, nonnegative=True)
    _na = no / (1 * U)
    _ur = uo / (0.02 * U)
    _th = to / (0.02 * U)
    _bound = turnover * carrier * _na / (1 + _na * (1 + _ur + _th))
    ur = cycle(rate=_bound * _ur, per_cycle=[move(1, no, ni), move(1, uo, ui)], publish_extent=True)
    th = cycle(rate=_bound * _th, per_cycle=[move(1, no, ni), move(1, to, ti)], publish_extent=True)


active = cell.stock(cytosol, "apical_slc28a1", U)
route = ApicalPyrimidines(carrier=active, no=sodium_out, ni=sodium_in,
                          uo=bath, ui=uridine, to=dt, ti=inside)
parts: tuple[Component, ...] = (
    route, Access(pool=dt).named("external_thymidine_access"),
    Access(pool=bath).named("external_uridine_access"),
    synthesis(active, 0 * U / T, source="Optional apical cohort."),
    degradation(active, 0.1 / T, source="Borrow CNT3 10 T lifetime."),
)
start: dict[Stock, Quantity] = {active: 0 * U}
