"""Nuclear CDK9–cyclin T2b contribution to the existing Pol II release flow.

CPX-322 (ComplexTab 95, physical interaction) describes a 1:1 complex
and pausing factor phosphorylation. Peng et al., Genes Dev 1998,
doi:10.1101/gad.12.5.755, Discussion, estimate ~10% of CDK9 associated
with T2b in HeLa nuclear extract. Recombinant complexes supported elongation
in vitro. The fraction measures association, not in-cell catalytic flux.

Normalize total CDK9 to 1 U. Assume all T2b complexes active and equal
specific activity across forms. Hold the preassembled enzyme fixed over
the short run, absorbing balanced replacement and constant active fraction.
The other 0.9 U are implicit. Keep the prior BRD4 enhancement separate
because its isoform composition is unknown. No extra Pol II exit is added.
"""

from cellmodel import Component, Quantity, Stock, U
from runs.nuclear_inventory import cell, nucleus

t2b_fraction = 0.1
active_t2b = cell.stock(nucleus, "active_cdk9_cyclin_t2b", U)
start: dict[Stock, Quantity] = {active_t2b: t2b_fraction * U}
parts: tuple[Component, ...] = ()
