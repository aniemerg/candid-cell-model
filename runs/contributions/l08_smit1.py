"""P53794 RHEA:72987. Conditional apical SMIT1 pulse. Use the
55 µM myo-inositol affinity for canine SMIT1 expressed in oocytes
(Hager et al., tabulated in doi:10.1016/j.febslet.2015.03.012) as
a proxy, giving 0.055 U at the SMIT2 bath mapping of 1 mM/U.
Assume no alternative sugar competition or associated KCNQ channels.

At fixed bath seed compare CDIPT and MIOX demand for matched SMIT1
versus SMIT2 pulses. Both transfer two Na per inositol delivered.
Include the existing IMPA contribution in the free inositol balance.
"""

from cellmodel import Component, Quantity, Stock, T, U, parameter, proportional, reads_amount, share
from runs.contributions.l08_smit2 import InositolSymport, bath, inositol, sodium_in, sodium_out
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class SurfaceSmit1(InositolSymport):
    source = (
        "Borrow SMIT2 sodium occupancy and turnover. At 3 U external "
        "Na and unit carriers the dilute bath hazards sum to about "
        "6.13/T. Allow 7/T before rationing. Fixed inward bias."
    )
    limit = parameter(7 / T, nonnegative=True)
    access = share(InositolSymport.bath, capacity=limit * InositolSymport.bath, grant=proportional)


carrier = cell.stock(cytosol, "apical_smit1", U)
route = SurfaceSmit1(carrier=carrier, bath=bath, product=inositol, no=sodium_out, ni=sodium_in,
                     km=0.055 * U)
parts: tuple[Component, ...] = (
    route,
    synthesis(carrier, 0 * U / T, source="Optional apical cohort."),
    degradation(carrier, 0.1 / T, source="Borrow SMIT2 10 T residence."),
)
start: dict[Stock, Quantity] = {carrier: 0 * U}
