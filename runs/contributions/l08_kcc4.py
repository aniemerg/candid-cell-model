"""Q9Y666 RHEA:72427. Optional surface KCC4 in a permissive swollen
state. PMID 10913127, Xenopus oocyte comparison, reports potassium
midpoints ~17.5 versus 25.5 mM for KCC4 and KCC1 and similar chloride
affinity. Use their ratio for the occupancy scale at fixed chloride,
without assigning molarity to the synthetic water and ion amounts.

Compare NKCC1 demand and Na/K pump recovery with equal active KCC4
or KCC1 sites. Each net outward event transfers one K and one Cl,
preserving each ion total. No implicit water movement or activation
by swelling. Run this cohort only under permissive conditions.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l09_kcc1 import (
    chloride_in, chloride_out, inside, outside, potassium_in, potassium_out,
)
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class SurfaceKcc4(Component):
    source = (
        "Borrow KCC1 turnover and symmetric activity products scaled "
        "by opposing water amounts squared. Vary only the reference "
        "term in the common denominator. Zero net demand at equal "
        "K-Cl concentration products before competing allocation."
    )
    active: Stock = reads_amount(U)
    ki: Stock = reads_amount(U)
    ko: Stock = reads_amount(U)
    ci: Stock = reads_amount(U)
    co: Stock = reads_amount(U)
    wi: Stock = reads_amount(U)
    wo: Stock = reads_amount(U)
    turnover = parameter(0.2 / T, nonnegative=True)
    relative = parameter(17.5 / 25.5, within=(0.001, 1000))
    _out = ki * ci * wo * wo
    _in = ko * co * wi * wi
    _scale = turnover * active / (relative * (1 * U * U * U * U) + _out + _in)
    export = cycle(rate=_scale * _out, per_cycle=[move(1, ki, ko), move(1, ci, co)], publish_extent=True)
    uptake = cycle(rate=_scale * _in, per_cycle=[move(1, ko, ki), move(1, co, ci)], publish_extent=True)


active = cell.stock(cytosol, "surface_active_kcc4", U)
route = SurfaceKcc4(active=active, ki=potassium_in, ko=potassium_out,
                    ci=chloride_in, co=chloride_out, wi=inside, wo=outside)
parts: tuple[Component, ...] = (
    route,
    synthesis(active, 0 * U / T, source="Optional active surface pulse."),
    degradation(active, 0.05 / T, source="Borrow KCC1 20 T lifetime, no mapping from hepatocyte hours."),
)
start: dict[Stock, Quantity] = {active: 0 * U}
