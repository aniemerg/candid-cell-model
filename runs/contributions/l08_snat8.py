"""A6NNN8 RHEA:73419 gives glutamine movement. PMID 25451601
supports neuronal SNAT8, sodium dependence and transport of glutamine
and histidine in a nonhuman model. Assume human one-Na cotransport
as in SNAT1, with neutral histidine, fixed inward drive and no H
countertransport. The precise ion ratio is unknown.

At fixed external glutamine vary the histidine pulse and compare
QARS1 charging and HARS1 use. Count each imported amino acid between
its bath and cytosol, tracking charging separately. Sodium uptake
equals the sum of both import extents. Omit alanine and arginine
competition during this selected pulse.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l05_snat1 import glutamine, outside
from runs.contributions.l08_snat5 import bath, his, sodium_in, sodium_out
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class SnatEight(Component):
    source = (
        "Assume rapid competitive binding with 0.3 U glutamine scale "
        "from SNAT1 and arbitrary 1 U histidine. Borrow SNAT4 1 U "
        "sodium scale. At 3 U Na match SNAT1 0.3/T maximal entry."
    )
    carrier: Stock = reads_amount(U)
    ni: Stock = reads_amount(U)
    no: Stock = reads_amount(U)
    qi: Stock = reads_amount(U)
    qo: Stock = reads_amount(U)
    hi: Stock = reads_amount(U)
    ho: Stock = reads_amount(U)
    kq = parameter(0.3 * U, within=(0.001, 1000))
    kh = parameter(1 * U, within=(0.001, 1000))
    activity = parameter(0.4 / T, nonnegative=True)
    _rate = activity * carrier * no / (no + 1 * U) / (1 + qo / kq + ho / kh)
    glutamine = cycle(rate=_rate * qo / kq,
                      per_cycle=[move(1, qo, qi), move(1, no, ni)], publish_extent=True)
    histidine = cycle(rate=_rate * ho / kh,
                      per_cycle=[move(1, ho, hi), move(1, no, ni)], publish_extent=True)


surface = cell.stock(cytosol, "surface_snat8", U)
route = SnatEight(carrier=surface, ni=sodium_in, no=sodium_out, qi=glutamine, qo=outside, hi=his, ho=bath)
parts: tuple[Component, ...] = (
    route,
    synthesis(surface, 0 * U / T, source="Optional mature neuronal surface cohort."),
    degradation(surface, 0.1 / T, source="Borrow SNAT1 10 T membrane lifetime."),
)
start: dict[Stock, Quantity] = {surface: 0 * U}
