"""Human-GEM MAR00060, O43772. Model the carrier-mediated path.
PMC10156126 discusses acetylcarnitine export via CACT. Use the
exchange mode of PMC8066319 for both directions, omitting slow
uniport. Existing TIMM9 supply and SLC25A20 loss apply to both.
Assume the dilute C16 coefficient 1/(U² T) for C2 as a sensitivity
case at low ester occupancy. No human C2 rate inferred.

Compare matrix CRAT acetyl-CoA recovery after a peroxisomal ester
pulse at fixed matrix CoA and varying matrix carnitine. Each
transport step moves one acetyl group and swaps one carnitine for
another. Sum free and esterified carnitine in all three locations.
"""
from cellmodel import Component, Quantity, Stock
from runs.contributions.l07_crat import ester
from runs.contributions.l08_cact_reverse import EsterReturn, carrier, carnitine, inner
from runs.contributions.l08_perox_crat import cyt
from runs.contributions.l09_turnover import Access


# Swap both pairs of ports to use the same coefficient for inward trips.
outward = EsterReturn(active=carrier, outer=carnitine, matrix=inner, acyl_c=cyt, acyl_m=ester)
inward = EsterReturn(active=carrier, outer=inner, matrix=carnitine, acyl_c=ester, acyl_m=cyt)
parts: tuple[Component, ...] = (
    outward.named("acetylcarnitine_exit"), inward.named("acetylcarnitine_entry"),
    Access(pool=cyt).named("cytosolic_acetylcarnitine_access"),
    Access(pool=ester).named("matrix_acetylcarnitine_access"),
)
start: dict[Stock, Quantity] = {}
