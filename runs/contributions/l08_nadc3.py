"""Human-GEM MAR05996. doi:10.1152/ajprenal.00360.2004 human
renal NaDC3 voltage clamp supports limited availability of divalent
citrate at neutral pH. Use the interstitial reservoir with intestinal
SLC35G1 absent. Keep apical NaDC1 and neuronal NaCT pools separate.
Assume last citrate pKa 6.4 and clamped pH 7.4, giving a divalent
fraction of 1/11 ignoring lower states, metals and activity corrections.

Compare ACLY and sodium pump demand for equal interstitial pulses
at different available fractions. Each uptake delivers one citrate
and three sodium. Protonation is buffered and voltage fixed inward.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l08_slc35g1 import bath, citrate_c
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_nak import sodium_in, sodium_out
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class RenalCitrate(Component):
    source = (
        "Low citrate pulse without competing dicarboxylates. Borrow "
        "NaDC1 unit dilute coefficient and sodium midpoint 3 U, Hill "
        "slope two. No transfer of succinate affinity to citrate."
    )
    active: Stock = reads_amount(U)
    bath: Stock = reads_amount(U)
    cyt: Stock = reads_amount(U)
    no: Stock = reads_amount(U)
    ni: Stock = reads_amount(U)
    fraction = parameter(1 / 11, within=(0, 1))
    efficiency = parameter(1 / (U * T), nonnegative=True)
    uptake = cycle(
        rate=efficiency * active * fraction * bath * no * no / (9 * U * U + no * no),
        per_cycle=[move(1, bath, cyt), move(3, no, ni)], publish_extent=True,
    )


active = cell.stock(cytosol, "basolateral_slc13a3", U)
route = RenalCitrate(active=active, bath=bath, cyt=citrate_c, no=sodium_out, ni=sodium_in)
parts: tuple[Component, ...] = (
    route, Access(pool=bath).named("interstitial_citrate_access"),
    synthesis(active, 0 * U / T, source="Optional basolateral renal delivery."),
    degradation(active, 0.1 / T, source="Borrow NaDC1 10 T lifetime."),
)
start: dict[Stock, Quantity] = {active: 0 * U}
