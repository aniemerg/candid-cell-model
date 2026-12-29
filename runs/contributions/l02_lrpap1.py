"""P30533. Can RAP retrieval limit receptor supply for hemopexin?

PMID 7774585 and doi:10.1152/physrev.00033.2007 motivate LRPAP1
shielding during LRP1 export. Assume one effective RAP binding unit
per protected receptor, permissive ER calcium, release in acidic Golgi
and rapid retrieval-receptor recognition before COPI return. Select
the fraction requiring RAP without assigning all LRP1 to that route.
PMID 31409872 supports TGN FURIN processing. Retain both subunits
together on surface delivery. Count all secretory states separately
from soluble cytosol. No ER exposure to extracellular ligands.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l06_cdh1_cleavage import furin
from runs.contributions.l11_a1m import receptor
from runs.contributions.l11_arf1 import active
from runs.contributions import l11_copi as back, l11_copii as forward
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class RAPDelivery(Component):
    source = (
        "Use LMAN1 unit capture and retrieval scales, 1 T release "
        "and 1 T FURIN processing at unit enzyme. Buffer water and "
        "hold RAP stable over the pulse. PMID 29449567 hepatocyte "
        "38.425 and 37.618 h half-lives have no T conversion here."
    )
    client: Stock = reads_amount(U)
    helper: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    arrived: Stock = reads_amount(U)
    released: Stock = reads_amount(U)
    precursor: Stock = reads_amount(U)
    enzyme: Stock = reads_amount(U)
    mature: Stock = reads_amount(U)
    capture = parameter(1 / (U * T), nonnegative=True)
    off = parameter(1 / T, nonnegative=True)
    cleavage = parameter(1 / (U * T), nonnegative=True)
    protect = cycle(rate=capture * client * helper, per_cycle=[move(1, client, bound), spend(1, helper)])
    detach = cycle(rate=off * arrived, per_cycle=[move(1, arrived, precursor), form(1, released)])
    cut = cycle(rate=cleavage * enzyme * precursor, per_cycle=[move(1, precursor, mature)], publish_extent=True)


client, rap, bound, loaded, outbound, arrived, released, precursor, mature, coated, inbound = states = tuple(
    cell.stock(cytosol, name, U) for name in (
        "er_pre_lrp1", "er_lrpap1", "er_lrp1_rap", "copii_lrp1_rap", "outbound_lrp1_rap",
        "golgi_lrp1_rap", "golgi_lrpap1", "golgi_pre_lrp1", "golgi_mature_lrp1",
        "copi_lrpap1", "inbound_lrpap1",
    )
)
parts: tuple[Component, ...] = (
    RAPDelivery(client=client, helper=rap, bound=bound, arrived=arrived, released=released,
                precursor=precursor, enzyme=furin, mature=mature),
    forward.Budding(cargo=bound, capacity=forward.free, loaded=loaded, outbound=outbound,
                    arrived=arrived).named("lrp1_rap_export"),
    back.CopiRetrieval(arf=active, donor=released, free=back.free, coated=coated, inbound=inbound,
                       destination=rap, recognition=0.5 / (U * U * T)).named("rap_retrieval"),
    forward.SurfaceDelivery(arrived=mature, exposed=receptor).named("lrp1_surface_delivery"),
)
# Replace a surface receptor fraction by client. Compare hemopexin
# and A2M uptake across RAP pulses. Bound through arrived retain
# one RAP each, released through inbound count RAP without receptor.
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
