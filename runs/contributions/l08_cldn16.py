"""Q9Y5I7. PMID 14628289 supports normal CLDN16 binding to
ZO-1 and junctional localization. Resolve targeting of an optional
mobile cohort upstream of l01_cldn19, without assigning Mg transport
to a transcellular pore. Follow Na return to lumen and SLC41A1
exchange at fixed CLDN19 and different TJP1 site availability.

Count CLDN16 in mobile, junctional and paired stocks. Assume negligible
PDZ depletion by this tracer and that already paired claudins remain
until dissociation. No synthesis or destruction in this short pulse.
"""

from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, proportional, reads_amount, share
from runs.contributions.l01_cldn19 import sixteen
from runs.contributions.l02_tjp1 import docked, linked
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class Cldn16Targeting(Component):
    source = (
        "Use the CLDN15 0.5 U organization midpoint to approximate "
        "rapid PDZ occupancy. Assume unit-time redistribution, capture "
        "proportional to occupancy and unpaired escape to its complement. "
        "Permit concurrent unit-scale pairing and exit at reference load."
    )
    mobile: Stock = reads_amount(U)
    junction: Stock = reads_amount(U)
    docked: Stock = reads_amount(U)
    linked: Stock = reads_amount(U)
    half = parameter(0.5 * U, within=(0.001, 1000))
    rate = parameter(1 / T, nonnegative=True)
    limit = parameter(2 / T, nonnegative=True)
    access = share(junction, capacity=limit * junction, grant=proportional)
    _scaffold = docked + linked
    capture = flow(source=mobile, target=junction, rate=rate * mobile * _scaffold / (half + _scaffold),
                   publish_total=True)
    escape = flow(source=junction, target=mobile, rate=rate * junction * half / (half + _scaffold),
                  publish_total=True)


mobile = cell.stock(cytosol, "mobile_cldn16", U)
parts: tuple[Component, ...] = (
    Cldn16Targeting(mobile=mobile, junction=sixteen, docked=docked, linked=linked),
)
start: dict[Stock, Quantity] = {mobile: 0 * U}
