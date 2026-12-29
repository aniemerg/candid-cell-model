"""One gamma4-positive CaV1.2 cohort under an imposed opening pulse.

Q9UBN1 GO:0005246 IDA and PMID 21127204 Figs 4–5 (HEK293T,
beta1b context). Association and subunit-dependent gating justify
separate opening parameters. No transfer of a voltage shift to a
hazard or inference of a universal sign for gamma4.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, proportional, reads_amount, share, spend
from runs.contributions.l01_cacnb2 import auxiliary
from runs.contributions.l08_cavassembly import CavAssembly, pore
from runs.contributions.l12_cav12 import conducting
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class GammaFour(Component):
    source = (
        "Assume one gamma4 per closed surface channel and persistent association "
        "through the pulse. Count bound gamma after opening via cumulative extent. "
        "Match binding to folding at unit input, cap both competing demands at "
        "their summed unit-input hazards. No synthesis or clearance in this pulse."
    )
    delta: Stock = reads_amount(U)
    closed: Stock = reads_amount(U)
    gamma: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    opened: Stock = reads_amount(U)
    ceiling = parameter(2 / T, nonnegative=True)
    binding = parameter(1 / (U * T), nonnegative=True)
    opening = parameter(0 / T, nonnegative=True)
    partners = share(delta, capacity=ceiling * delta, grant=proportional)
    routes = share(closed, capacity=ceiling * closed, grant=proportional)
    recruit = cycle(rate=binding * gamma * closed,
                    per_cycle=[spend(1, gamma), spend(1, closed), form(1, bound)])
    activate = cycle(rate=opening * bound, per_cycle=[spend(1, bound), form(1, opened)],
                     publish_extent=True)


beta, folded, assembled, surface, gamma, bound = (
    cell.stock(cytosol, name, U) for name in (
        "available_cacnb1b", "cacna1c_cacnb1b", "intracellular_cav12_beta1b_d1",
        "closed_surface_cav12_beta1b_d1", "available_cacng4", "closed_cav12_beta1b_d1_gamma4",
    )
)
assembly = CavAssembly(pore=pore, beta=beta, auxiliary=auxiliary, folded=folded,
                       assembled=assembled, surface=surface, conducting=conducting).named("cav12_beta1b")
gating = GammaFour(delta=auxiliary, closed=surface, gamma=gamma, bound=bound, opened=conducting)
parts: tuple[Component, ...] = (assembly, gating)
# Compare gamma at 0 vs 1 U with unit pore, beta1b, delta1 and bath.
# At 1/T unbound and illustrative 0.5/T bound opening, expect delayed
# calcium entry and pump demand. Free + closed-bound + activated gamma is fixed.
start: dict[Stock, Quantity] = {s: 0 * U for s in (beta, folded, assembled, surface, gamma, bound)}
