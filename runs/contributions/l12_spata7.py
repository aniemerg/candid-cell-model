"""Optional photoreceptor cohort competing for common ER export slots.

Q9P0W8 rows 729913, 729915, 729923 (ISS). PMID 25398945 reports
SPATA7 interaction with RPGRIP1 and rhodopsin mislocalization in mice.
PMC4541489 supports the secretory route. Follow rod opsin equivalents
without chromophore or oligomer accounting. No direct motor assignment.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, parameter, reads_amount, spend
from runs.contributions import l11_copii as coat
from runs.contributions.l08_dynein2 import cilium
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class ConnectingCilium(Component):
    source = (
        "Assume one effective SPATA7 unit recruits one RPGRIP1 unit. "
        "Use assembled capacity to promote entry while retaining basal "
        "passage. Assume a 1 T encounter scale at unit supply, a 4 T "
        "scaffold lifetime and 1 T transit at full unit occupancy. "
        "The pending inner segment cohort may still enter later."
    )
    spata: Stock = reads_amount(U)
    partner: Stock = reads_amount(U)
    assembled: Stock = reads_amount(U)
    inner: Stock = reads_amount(U)
    outer: Stock = reads_amount(U)
    recruitment = parameter(1 / (U * T), nonnegative=True)
    escape = parameter(0.25 / T, nonnegative=True)
    basal = parameter(0.1 / T, nonnegative=True)
    gain = parameter(0.9 / (U * T), nonnegative=True)
    recruit = cycle(rate=recruitment * spata * partner,
                    per_cycle=[spend(1, spata), spend(1, partner), form(1, assembled)])
    release = cycle(rate=escape * assembled,
                    per_cycle=[spend(1, assembled), form(1, spata), form(1, partner)])
    pass_cilium = flow(source=inner, target=outer,
                       rate=(basal + gain * assembled) * inner, publish_total=True)


er, loaded, outbound, golgi, inner = (
    cell.stock(cytosol, "rod_opsin_" + label, U)
    for label in ("er", "copii", "outbound", "golgi", "periciliary")
)
outer = cell.stock(cilium, "rod_opsin_outer_segment", U)
spata = cell.stock(cilium, "spata7_free", U)
partner = cell.stock(cilium, "rpgrip1_free", U)
assembled = cell.stock(cilium, "spata7_rpgrip1", U)
export = coat.Budding(cargo=er, capacity=coat.free, loaded=loaded, outbound=outbound,
                      arrived=golgi).named("rod_opsin_export")
arrival = coat.SurfaceDelivery(arrived=golgi, exposed=inner).named("rod_opsin_arrival")
entry = ConnectingCilium(spata=spata, partner=partner, assembled=assembled, inner=inner, outer=outer)
parts: tuple[Component, ...] = (export, arrival, entry)
# Add ER cargo and SPATA7 in the rod state. Preserve both scaffold
# components and all six cargo states during this short transport pulse.
start: dict[Stock, Quantity] = {
    er: 0 * U, loaded: 0 * U, outbound: 0 * U, golgi: 0 * U, inner: 0 * U, outer: 0 * U,
    spata: 0 * U, partner: 1 * U, assembled: 0 * U,
}
