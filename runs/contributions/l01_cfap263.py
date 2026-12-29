"""Resolve exchange of CCDC113 between satellites and the centrosome.

Q9H0I3, PMID 25074808 Fig 3. In RPE1 cells CCDC113 localization at
PCM1-positive puncta depends on microtubules and PCM1, with centrosome
localization after satellite dispersal. Represent satellite residence
without claiming direct binding. Vary CFAP263 at fixed PCM1 capacity
and compare C2CD3 mother capture and OFD1 clearance. Sum all three
forms for CFAP263 and include satellite in the PCM1 site balance.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, move, parameter, reads_amount, spend
from runs.contributions.l09_turnover import Access
from runs.contributions.l12_c2cd3_capture import slots, polymer
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class SatelliteExchange(Component):
    source = (
        "Assume one common satellite slot, borrowing C2CD3 encounter "
        "and 1 T residence with 1 U microtubule half-effect. Assume "
        "reversible centrosome targeting through the soluble pool on "
        "the same scale with excess docking capacity and 2/T access."
    )
    mobile: Stock = reads_amount(U)
    tracks: Stock = reads_amount(U)
    vacant: Stock = reads_amount(U)
    satellite: Stock = reads_amount(U)
    center: Stock = reads_amount(U)
    contact = parameter(1 / (U * T), nonnegative=True)
    half = parameter(1 * U, within=(0.001, 1000))
    off = parameter(1 / T, nonnegative=True)
    dock = parameter(1 / T, nonnegative=True)
    capture = cycle(rate=contact * mobile * vacant * tracks / (half + tracks),
                    per_cycle=[move(1, mobile, satellite), spend(1, vacant)])
    leave = cycle(rate=off * satellite, per_cycle=[move(1, satellite, mobile), form(1, vacant)])
    target = flow(source=mobile, target=center, rate=dock * mobile)
    return_mobile = flow(source=center, target=mobile, rate=off * center)


mobile, satellite, center = (cell.stock(cytosol, name, U) for name in
                             ("mobile_cfap263", "satellite_cfap263", "centrosomal_cfap263"))
parts: tuple[Component, ...] = (
    Access(pool=mobile).named("mobile_cfap263_access"),
    SatelliteExchange(mobile=mobile, tracks=polymer, vacant=slots, satellite=satellite, center=center),
)
start: dict[Stock, Quantity] = {mobile: 0 * U, satellite: 0 * U, center: 0 * U}
