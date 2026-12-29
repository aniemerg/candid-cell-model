"""Q9NR82 RHEA:29463. Optional neuronal KCNQ3/5 M-current.
PMID 10816588 supports KCNQ3/5 heteromers. PMID 26958886 supports
PIP2-dependent gating in HEK293T cells. Assume 2:2 as for KCNQ2/3
and match transport parameters to isolate competition. No assertion
of exclusive pairing, equal measured affinities or voltage prediction.

Compare KCNQ2/3 assembly and pump use with fixed KCNQ2 and KCNQ3
and increasing available KCNQ5. Count two KCNQ3 per tetramer in
both populations and two KCNQ5 per new channel. Closed chain pulse
without turnover. Each released K enters the finite pump-facing bath.
"""

from cellmodel import Component, Quantity, Stock, T, U, parameter, proportional, share
from runs.contributions.l08_kcnq3 import MChannel, pip2, potassium_in, potassium_out, three
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class Kv75(MChannel):
    source = (
        "Use KCNQ5 for the alternative partner port two. Permit both "
        "nominal demands (2 U/T each at two units of each subunit) "
        "with shared KCNQ3 access of two pools per T."
    )
    limit = parameter(2 / T, nonnegative=True)
    access = share(MChannel.three, capacity=limit * MChannel.three, grant=proportional)


five = cell.stock(cytosol, "available_kcnq5", U)
surface = cell.stock(cytosol, "surface_kcnq3_kcnq5", U)
route = Kv75(two=five, three=three, surface=surface, lipid=pip2,
             inside=potassium_in, outside=potassium_out)
parts: tuple[Component, ...] = (route,)
start: dict[Stock, Quantity] = {five: 0 * U, surface: 0 * U}
