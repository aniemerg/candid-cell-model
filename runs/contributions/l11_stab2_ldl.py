"""Use the same mildly oxidized LDL pulse as STAB1. Compare HA
clearance and LIPA delivery at fixed STAB2. Count occupied once
in both receptor and intact ester totals. One site returns per
particle delivered. Keep the common STAB2 allocation unchanged.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l11_msr1 import particle, ester
from runs.contributions.l11_stab2 import free
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class StabilinTwoCapture(Component):
    source = (
        "R-HSA-2247511 PMID 21030611 endothelial and transfected "
        "cell uptake. Stabilin-2 favored more oxidized particles, "
        "unlike stabilin-1. For mild oxidation assume half STAB1 "
        "capture as a sensitivity case, retain its 2 T release "
        "and delivery intervals. Treat one occupied trafficking "
        "unit as unavailable to glycans without inferring a common "
        "binding epitope. Use extracellular tracer independent of "
        "the total APOB content of liver cells."
    )
    sites: Stock = reads_amount(U)
    outside: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    lipid: Stock = reads_amount(U)
    binding = parameter(0.5 / (U * T), nonnegative=True)
    escape = parameter(0.5 / T, nonnegative=True)
    uptake = parameter(0.5 / T, nonnegative=True)
    bind = cycle(rate=binding * sites * outside,
                 per_cycle=[move(1, outside, bound), spend(1, sites)])
    dissociate = cycle(rate=escape * bound, per_cycle=[move(1, bound, outside), form(1, sites)])
    deliver = cycle(rate=uptake * bound,
                    per_cycle=[move(1, bound, lipid), form(1, sites)], publish_extent=True)


occupied = cell.stock(cytosol, "stab2_oxldl", U)
parts: tuple[Component, ...] = (
    StabilinTwoCapture(sites=free, outside=particle, bound=occupied, lipid=ester),
)
start: dict[Stock, Quantity] = {occupied: 0 * U}
