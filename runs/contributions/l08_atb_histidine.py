"""Glutamine has first access to ATB0+ in the shared cell.

Compare HARS1 charging and Na pump demand at matched histidine supply
with varied glutamine outside. Per entry count one bath histidine,
two Na and one chloride transferred to cytosol.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l05_snat1 import outside
from runs.contributions.l06_slc6a14 import carrier, chloride_out, chloride_in
from runs.contributions.l08_snat5 import bath, his
from runs.contributions.l10_nak import sodium_out, sodium_in


class HistidineEntry(Component):
    source = (
        "Human-GEM MAR09593 and Q9UN76 histidine-specific equation. Use "
        "two Na for this cargo, retaining l06_slc6a14 three for glutamine "
        "given substrate-dependent coupling (doi:10.1021/acs.biochem.5c00118). "
        "Assume histidine can use only the fraction left after glutamine "
        "occupancy. Borrow 0.3 U amino acid midpoint, 1 U ion midpoints "
        "and 1/T maximum turnover from that inward model."
    )
    surface: Stock = reads_amount(U)
    gln: Stock = reads_amount(U)
    external: Stock = reads_amount(U)
    internal: Stock = reads_amount(U)
    no: Stock = reads_amount(U)
    ni: Stock = reads_amount(U)
    co: Stock = reads_amount(U)
    ci: Stock = reads_amount(U)
    turnover = parameter(1 / T, nonnegative=True)
    half = parameter(0.3 * U, within=(0.001, 1000))
    _residual = surface * (0.3 * U) / (0.3 * U + gln)
    _na = no / (1 * U + no)
    entry = cycle(
        rate=turnover * _residual * external / (half + external) * _na * _na * co / (1 * U + co),
        per_cycle=[move(1, external, internal), move(2, no, ni), move(1, co, ci)],
        publish_extent=True,
    )


parts: tuple[Component, ...] = (
    HistidineEntry(surface=carrier, gln=outside, external=bath, internal=his,
                   no=sodium_out, ni=sodium_in, co=chloride_out, ci=chloride_in),
)
start: dict[Stock, Quantity] = {}
