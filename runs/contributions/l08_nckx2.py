"""Q9UI40 RHEA:69967. Cone outer segment NCKX2. PMID 26631410
compares reverse exchange in human NCKX1-4 expressed in HEK cells,
supporting shared ion dependence at this resolution.

Compare CNGA3/B3 gating at subsaturating cGMP with varied NCKX2.
Net extrusion relieves calcium inhibition while importing four sodium
per calcium and potassium released. Sum each species across bath
and cytosol with the other calcium stores. Assume no rod cohort.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l08_nckx1 import RodExchange
from runs.contributions.l08_nckx3 import calcium, bath, sodium_in, sodium_out, potassium_in, potassium_out
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class ConeExchange(RodExchange):
    source = (
        "Borrow NCKX1 ion occupancy, 0.5/T forward turnover and "
        "reverse bias 0.22 at assumed fixed -40 mV. Equivalent "
        "forward rates in cones are an assumption."
    )


carrier = cell.stock(cytosol, "cone_outer_segment_nckx2", U)
route = ConeExchange(active=carrier, ni=sodium_in, no=sodium_out, ci=calcium,
                     co=bath, ki=potassium_in, ko=potassium_out)
parts: tuple[Component, ...] = (
    route,
    synthesis(carrier, 0 * U / T, source="Optional cone outer segment pulse."),
    degradation(carrier, 0.1 / T, source="Borrow NCKX1 10 T lifetime."),
)
start: dict[Stock, Quantity] = {carrier: 0 * U}
