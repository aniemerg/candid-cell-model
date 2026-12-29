"""P30531 RHEA:70687. PMC2229459, voltage-clamped GAT1
cotransport and reverse substrate dependence. Select tightly coupled
2 Na, 1 chloride and 1 GABA in both directions. Use equal effective
volumes. No leak or voltage evolution. Each entry moves one net
positive charge into the cell.

With identical GAD input and GABA bath, shift the sodium gradient.
Compare VGAT loading, pump demand and external rho1 occupancy.
Include bound and vesicular GABA when following the GABA balance.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l08_taut import outside, inside, chloride_out, chloride_in
from runs.contributions.l10_nak import sodium_out, sodium_in
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class GatOne(Component):
    source = (
        "Assume symmetric competition of fully loaded orientations. "
        "Use 3 U Na and Cl scales, 1 U GABA and 0.3/T turnover for "
        "GAT2-like reference entry at empty internal load. Apply "
        "exp(F Vm/RT) to reversal, 0.1 at assumed -61.5 mV and 310 K."
    )
    carrier: Stock = reads_amount(U)
    bath: Stock = reads_amount(U)
    cyt: Stock = reads_amount(U)
    no: Stock = reads_amount(U)
    ni: Stock = reads_amount(U)
    co: Stock = reads_amount(U)
    ci: Stock = reads_amount(U)
    turnover = parameter(0.3 / T, nonnegative=True)
    bias = parameter(0.1, within=(0.001, 1000))
    _out = (no / (3 * U)) * (no / (3 * U)) * (co / (3 * U)) * (bath / (1 * U))
    _in = (ni / (3 * U)) * (ni / (3 * U)) * (ci / (3 * U)) * (cyt / (1 * U))
    _scale = turnover * carrier / (1 + _in + _out)
    entry = cycle(rate=_scale * _out,
                  per_cycle=[move(1, bath, cyt), move(2, no, ni), move(1, co, ci)], publish_extent=True)
    exit_gaba = cycle(rate=_scale * bias * _in,
                      per_cycle=[move(1, cyt, bath), move(2, ni, no), move(1, ci, co)], publish_extent=True)


carrier = cell.stock(cytosol, "surface_gat1", U)
route = GatOne(carrier=carrier, bath=outside, cyt=inside, no=sodium_out,
               ni=sodium_in, co=chloride_out, ci=chloride_in)
parts: tuple[Component, ...] = (
    route,
    synthesis(carrier, 0 * U / T, source="Optional neuronal pulse. Hepatocyte totals lack site mapping."),
    degradation(carrier, 0.1 / T, source="Borrow GAT2 10 T residence."),
)
start: dict[Stock, Quantity] = {carrier: 0 * U}
