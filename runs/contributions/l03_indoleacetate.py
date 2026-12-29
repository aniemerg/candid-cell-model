"""Human-GEM MAR00051 RHEA:31216. Select ALDH2 P05091.
MAOA releases 5-hydroxyindoleacetaldehyde outside the matrix.
Track the accessible neutral fraction explicitly. Assume dilute
turnover per tetramer as in l03_oxidation. Preserve 5-HIAA as
a distinct product. Buffer water and protons.
"""

from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, reads_amount
from runs.contributions.l03_oxidation import AldehydeOxidation, tetramer, nad, nadh
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_maoa import aldehyde
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell


class IndoleAldehydeExchange(Component):
    source = (
        "Assume reversible permeability and equal accessible volumes. "
        "Use one T for exchange at unit gradient as a sensitivity scale. "
        "No transport protein or measured permeability inferred."
    )
    outside: Stock = reads_amount(U)
    inside: Stock = reads_amount(U)
    permeability = parameter(1 / T, nonnegative=True)
    enter = flow(source=outside, target=inside, rate=permeability * outside, publish_total=True)
    leave = flow(source=inside, target=outside, rate=permeability * inside, publish_total=True)


cargo = cell.stock(matrix, "hydroxyindoleacetaldehyde", U)
acid = cell.stock(matrix, "hydroxyindoleacetate", U)
parts: tuple[Component, ...] = (
    IndoleAldehydeExchange(outside=aldehyde, inside=cargo),
    Access(pool=cargo).named("matrix_indolealdehyde_access"),
    AldehydeOxidation(enzyme=tetramer, substrate=cargo, product=acid,
                      oxidized=nad, reduced=nadh).named("aldh2_indoleacetate"),
)
# At fixed MAOA flux vary ALDH2 assembly. One aldehyde lost across
# both pools gives one 5-HIAA and one NADH for complex I.
start: dict[Stock, Quantity] = {cargo: 0 * U, acid: 0 * U}
