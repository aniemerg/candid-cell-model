"""A finite bath can become a sink as cytosolic LDH produces lactate.

P53985 GO:0015650 and GO:0035879. Borrow ordered proton then lactate
binding and electroneutral 1:1 transfer from PMCID PMC2094104, cerebral
transport model discussion. Approximate equal accessible volumes, rapid
binding and symmetric translocation. Exchangeable proton amounts proxy
activities on an arbitrary buffer scale. No calibrated pH or voltage.
As in l06_asct1, index the bath alongside cytosol with distinct stocks.
"""

from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend,
)
from cellmodel import proportional, share
from runs.contributions.l06_ldh4 import lactate
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class ProtonLactateExchange(Component):
    source = (
        "Synthetic common occupancy denominator for mutually exclusive sides. "
        "Assume 1 U binding scales and two translocations per T at saturation. "
        "Without other allocation limits the sign follows Hout*Lout - Hin*Lin."
    )
    carrier: Stock = reads_amount(U)
    inside: Stock = reads_amount(U)
    outside: Stock = reads_amount(U)
    inner_h: Stock = reads_amount(U)
    outer_h: Stock = reads_amount(U)
    turnover = parameter(2 / T, nonnegative=True)
    h_scale = parameter(1 * U, within=(0.001, 1000))
    l_scale = parameter(1 * U, within=(0.001, 1000))
    ceiling = parameter(3 / T, nonnegative=True)
    access = share(inside, capacity=ceiling * inside, grant=proportional)
    occupancy = h_scale * l_scale + inner_h * (l_scale + inside) + outer_h * (l_scale + outside)
    inward = cycle(
        rate=turnover * carrier * outer_h * outside / occupancy,
        per_cycle=[spend(1, outside), spend(1, outer_h), form(1, inside), form(1, inner_h)],
        publish_extent=True,
    )
    outward = cycle(
        rate=turnover * carrier * inner_h * inside / occupancy,
        per_cycle=[spend(1, inside), spend(1, inner_h), form(1, outside), form(1, outer_h)],
        publish_extent=True,
    )


active = cell.stock(cytosol, "surface_mct1", U)
outside = cell.stock(cytosol, "lactate_outside", U)
h_in = cell.stock(cytosol, "exchangeable_protons", U)
h_out = cell.stock(cytosol, "exchangeable_protons_outside", U)
reaction = ProtonLactateExchange(carrier=active, inside=lactate, outside=outside,
                                 inner_h=h_in, outer_h=h_out)
# Small bath lactate pulse and symmetric initial proton availability.
# The bath lactate pool is drawn by this exchange, by the paired trips
# of l08_mct1_pair and by sodium-coupled entry in l08b_smct1_cargoes.
# One policy belongs with the declaration, so it is added here.
parts: tuple[Component, ...] = (
    reaction, Access(pool=outside).named("external_lactate_access"),
    synthesis(active, 0.1 * U / T, source="Assume balanced maturation at 1 U active enzyme."),
    degradation(active, 0.1 / T, source="Illustrative mean active lifetime 10 T."),
)
start: dict[Stock, Quantity] = {active: 1 * U, outside: 0.1 * U, h_in: 1 * U, h_out: 1 * U}
