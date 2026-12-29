"""MAR11785. Reversible inward and outward 2-oxobutyrate
symport through the same mature surface MCT2 sites. Assume the
ancillary partner is available as in l03_mct2. Compare GPT and
BCKDH input at fixed CTH supply under competing pyruvate load.
Each 2-oxobutyrate translocation carries one proton in the same
direction. Include transamination and MPC exchange in the C4 balance.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions import l03_mct2 as surface
from runs.contributions.l06_cth import ketoacid
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class MinorKetoacid(Component):
    source = (
        "Human-GEM substrate assignment supported indirectly by rat "
        "MCT2 oocyte uptake of other 2-oxoacids PMID 10417314. Borrow "
        "l03_mct2 2/T and 0.025 U pyruvate, 0.5 U lactate midpoints at "
        "1 mM/U. Assume C4 midpoint 0.5 U. Give those original fluxes "
        "priority. Use only their residual turnover for 2-oxobutyrate."
    )
    carrier: Stock = reads_amount(U)
    hi: Stock = reads_amount(U)
    ho: Stock = reads_amount(U)
    li: Stock = reads_amount(U)
    lo: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    po: Stock = reads_amount(U)
    ci: Stock = reads_amount(U)
    co: Stock = reads_amount(U)
    turnover = parameter(2 / T, nonnegative=True)
    kp = parameter(0.025 * U, within=(0.001, 1000))
    kl = parameter(0.5 * U, within=(0.001, 1000))
    kc = parameter(0.5 * U, within=(0.001, 1000))
    _vacant = 1 * U + hi + ho
    _busy = 3 * hi * (li / kl + pi / kp) + 3 * ho * (lo / kl + po / kp)
    _spare = turnover * carrier * _vacant / (_vacant + _busy)
    _rate = 3 * _spare / (_vacant + 3 * (hi * ci + ho * co) / kc)
    entry = cycle(rate=_rate * ho * co / kc,
                  per_cycle=[move(1, ho, hi), move(1, co, ci)], publish_extent=True)
    exit = cycle(rate=_rate * hi * ci / kc,
                 per_cycle=[move(1, hi, ho), move(1, ci, co)], publish_extent=True)


bath = cell.stock(cytosol, "outside_2_oxobutyrate", U)
parts: tuple[Component, ...] = (
    MinorKetoacid(carrier=surface.active, hi=surface.h_in, ho=surface.h_out,
                  li=surface.lactate, lo=surface.outside,
                  pi=surface.pyruvate, po=surface.bath_pyruvate, ci=ketoacid, co=bath),
)
start: dict[Stock, Quantity] = {bath: 0 * U}
