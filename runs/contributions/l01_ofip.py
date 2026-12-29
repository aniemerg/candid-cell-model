"""Partition newly supplied OFD1 through OFIP and FOR20 recruitment.

CORUM 6441, PMID 26643951 shows interdependent recruitment in human
RPE1 cells. Model a conditional cytosolic input upstream of both existing
destination-specific pulses. Assume a minimal 1:1:1 set and no partner
recycling during observation. Destination tags count deposited OFIP
and FOR20 together after OFD1 handoff without asserting continued binding.

Compare C2CD3 licensing and PCM1 occupancy at fixed OFD1 precursor
with limiting FOR20. Count one of each in the intermediate, one pair
in each destination tag and one OFD1 along each existing downstream
route. Replace direct pulses when using this recruitment scenario.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l09_turnover import Access
from runs.contributions.l12_c2cd3 import ofd1
from runs.contributions.l12_ofd1 import incoming
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class OfipDelivery(Component):
    source = (
        "Assume commitment in 1 T at unit partners as in satellite "
        "capture. Split a 1/T handoff equally in the absence of a "
        "measured partition. PCM1 attachment is charged downstream."
    )
    precursor: Stock = reads_amount(U)
    ofip: Stock = reads_amount(U)
    for20: Stock = reads_amount(U)
    unit: Stock = reads_amount(U)
    distal: Stock = reads_amount(U)
    satellite: Stock = reads_amount(U)
    distal_pair: Stock = reads_amount(U)
    satellite_pair: Stock = reads_amount(U)
    join = parameter(1 / (U * U * T), nonnegative=True)
    local = parameter(0.5 / T, nonnegative=True)
    remote = parameter(0.5 / T, nonnegative=True)
    assemble = cycle(rate=join * precursor * ofip * for20,
                     per_cycle=[move(1, precursor, unit), spend(1, ofip), spend(1, for20)])
    recruit = cycle(rate=local * unit, per_cycle=[move(1, unit, distal), form(1, distal_pair)],
                    publish_extent=True)
    divert = cycle(rate=remote * unit, per_cycle=[move(1, unit, satellite), form(1, satellite_pair)],
                   publish_extent=True)


precursor, ofip, for20, unit, distal_pair, satellite_pair = (
    cell.stock(cytosol, label, U) for label in (
        "ofd1_before_partition", "free_kiaa0753", "free_cep20", "ofd1_ofip_for20",
        "distal_ofip_for20", "satellite_directed_ofip_for20",
    )
)
parts: tuple[Component, ...] = (
    OfipDelivery(precursor=precursor, ofip=ofip, for20=for20, unit=unit, distal=ofd1,
                 satellite=incoming, distal_pair=distal_pair, satellite_pair=satellite_pair),
    Access(pool=unit).named("ofip_delivery_access"),
)
start: dict[Stock, Quantity] = {
    s: 0 * U for s in (precursor, ofip, for20, unit, distal_pair, satellite_pair)
}
