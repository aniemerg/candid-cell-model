"""PMC2198804 supports JIP2 as kinesin cargo and the ApoER2
association. Assume a neuronal LRP8 carrier subset using KLC1,
followed by surface delivery under optional sustained Reelin.
At fixed CLSTN1 cargo vary JIP2 and follow distal calsyntenin and
Crk occupancy. Count one LRP8 per free carrier, adapted, moving,
delivered and subsequent DAB1 site. JIP2 remains with the receptor
until insertion. Count two KLC1 and one heavy dimer while moving.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l01_dab1 import sites
from runs.contributions.l07_esbaf45 import BAF45Binding
from runs.contributions.l09_turnover import Access
from runs.contributions.l12_clstn1 import AxonalDocking, mobile, klc1, polymer, atp_c, adp_c, phosphate_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class ApoER2Loading(BAF45Binding):
    source = "Assume one JIP2 per available ApoER2 tail, 1/(U T) capture and 2 T residence."


class ScaffoldTransit(AxonalDocking):
    source = (
        "Borrow CLSTN1 KLC1 loading 1/(U³ T), escape 0.5/T and "
        "1/(U T) trip at 1 U track midpoint. One effective ATP per trip."
    )


class ReelinEntry(Component):
    source = (
        "Assume effective insertion, scaffold release and engagement "
        "in 1 T only in Reelin-exposed scenario. Buffer ligand and "
        "clustering as in l01_dab1. No ligand-independent entry."
    )
    arrived: Stock = reads_amount(U)
    exposed: Stock = reads_amount(U)
    released: Stock = reads_amount(U)
    exposure = parameter(0, within=(0, 1))
    insertion = parameter(1 / T, nonnegative=True)
    engage = cycle(rate=insertion * exposure * arrived,
                   per_cycle=[move(1, arrived, exposed), form(1, released)], publish_extent=True)


carrier, jip2, adapted, moving, distal = stocks = tuple(
    cell.stock(cytosol, name, U) for name in
    ("lrp8_carrier", "available_mapk8ip2", "lrp8_jip2", "moving_lrp8_jip2", "distal_lrp8_jip2")
)
parts: tuple[Component, ...] = (
    Access(pool=klc1).named("shared_klc1_access"),
    Access(pool=adapted).named("jip2_carrier_access"),
    ApoER2Loading(scaffold=carrier, partner=jip2, assembled=adapted),
    ScaffoldTransit(motor=mobile, light=klc1, cargo=adapted, moving=moving, distal=distal,
                    track=polymer, atp=atp_c, adp=adp_c, pi=phosphate_c),
    ReelinEntry(arrived=distal, exposed=sites, released=jip2),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in stocks}
