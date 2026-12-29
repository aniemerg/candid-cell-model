"""P48066 RHEA:70687, human GAT3 (PMID 7874447).
PMID 24273530 summarizes mouse GAT3 and GAT1 apparent GABA Km
of 0.8 and 8 µM. Transfer only their ratio to the human illustration.
At 3 U each external Na and Cl with empty cytosol, effective GABA
half uptake is one tenth of the GAT1 reference. Mirror internally.

Compare Na/K pump use and free bath GABA after equal small pulses
in alternative GAT1 and GAT3 contexts. Count free and bound GABA.
Each inward event moves one GABA, two sodium and one chloride,
net one positive charge. Reversal returns all four to the bath.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l08_taut import outside, inside, chloride_out, chloride_in
from runs.contributions.l10_nak import sodium_out, sodium_in
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class GatThree(Component):
    source = (
        "Assume symmetric competition of fully loaded orientations. "
        "Use 3 U Na and Cl scales, 0.1 U GABA and 0.3/T turnover for "
        "GAT1-like maximal reference entry at empty internal load. Apply "
        "exp(F Vm/RT) to reversal, 0.1 at assumed -61.5 mV and 310 K."
    )
    carrier: Stock = reads_amount(U)
    bath: Stock = reads_amount(U)
    cyt: Stock = reads_amount(U)
    no: Stock = reads_amount(U)
    ni: Stock = reads_amount(U)
    co: Stock = reads_amount(U)
    ci: Stock = reads_amount(U)
    half = parameter(0.1 * U, within=(0.001, 1000))
    turnover = parameter(0.3 / T, nonnegative=True)
    bias = parameter(0.1, within=(0.001, 1000))
    _out = (no / (3 * U)) * (no / (3 * U)) * (co / (3 * U)) * (bath / half)
    _in = (ni / (3 * U)) * (ni / (3 * U)) * (ci / (3 * U)) * (cyt / half)
    _scale = turnover * carrier / (1 + _in + _out)
    entry = cycle(rate=_scale * _out,
                  per_cycle=[move(1, bath, cyt), move(2, no, ni), move(1, co, ci)], publish_extent=True)
    exit_gaba = cycle(rate=_scale * bias * _in,
                      per_cycle=[move(1, cyt, bath), move(2, ni, no), move(1, ci, co)], publish_extent=True)


carrier = cell.stock(cytosol, "surface_gat3", U)
route = GatThree(carrier=carrier, bath=outside, cyt=inside, no=sodium_out,
               ni=sodium_in, co=chloride_out, ci=chloride_in)
parts: tuple[Component, ...] = (
    route,
    synthesis(carrier, 0 * U / T, source="Optional astroglial surface pulse."),
    degradation(carrier, 0.1 / T, source="Borrow GAT2 10 T residence."),
)
start: dict[Stock, Quantity] = {carrier: 0 * U}
