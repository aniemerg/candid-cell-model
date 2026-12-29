"""Connect cytosolic NAD+ to the nuclear sirtuin and salvage balance.

R-HSA-9961806. Cambronne et al. (PMC6530784) measured free NAD+
at 106 µM cytoplasmic and 109 µM nuclear in HEK293T, overlapping
confidence intervals. Use passive equilibration as a working hypothesis.
Equal effective sampled volumes make the 1 U reference pools comparable.
No estimate of actual cell volumes, pore permeability or bound fractions.

Compare equal initial pools with exchange absent or present while SIRT1
consumes nuclear NAD. Follow BMAL1 deacetylation and cytosolic IMPDH1
oxidation. Import minus return cancels in total NAD across both pools.
Use existing access limits on each side. No NADH or matrix transit here.
"""
from cellmodel import Component, Quantity, Stock, T, flow, parameter, reads_amount, U
from runs.contributions.l06_ldh4 import nad as cytosolic
from runs.contributions.l07_sirt1 import nad as nuclear


class PoreExchange(Component):
    source = (
        "Assume 0.25/T each way. With no other demands the free "
        "difference relaxes at 0.5/T, the unit-input SIRT1 scale."
    )
    outside: Stock = reads_amount(U)
    inside: Stock = reads_amount(U)
    passage = parameter(0.25 / T, nonnegative=True)
    entry = flow(source=outside, target=inside, rate=passage * outside, publish_total=True)
    leave = flow(source=inside, target=outside, rate=passage * inside, publish_total=True)


parts: tuple[Component, ...] = (PoreExchange(outside=cytosolic, inside=nuclear).named("nad_pore"),)
start: dict[Stock, Quantity] = {}
