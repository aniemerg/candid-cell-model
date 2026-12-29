"""Reversible matrix acetyl buffering competes for the shuttle counter-substrate.

P43155 GO:0004092, GO:0005739. Rat tissue observations (Biochem J
doi:10.1042/bj1050953) support acetylcarnitine as a reversible reservoir.
PMID 237900 reports near-unit-scale equilibrium under physiological ionic
conditions. Use a symmetric illustrative ratio of one for the two dilute
rate constants. No inference of a human tissue concentration or net flux.

Add matrix CRAT (e.g. 0.25 U with matching 0.025 U/T supply) to a pulse
of acetyl-CoA and palmitoylcarnitine. Compare carrier exchange at the
same starting matrix carnitine. The ester retains one carnitine and one
acetyl equivalent, with CoA returned. No short-chain ester export here.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l03_bbox1 import inner
from runs.contributions.l03_pdk4 import acetyl_coa, coa
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class CarnitineBuffer(Component):
    source = "P43155. Match the shuttle scale at 1 U enzyme and unit reactants."
    enzyme: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    carnitine: Stock = reads_amount(U)
    ester: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    forward = parameter(1 / (U * U * T), nonnegative=True)
    reverse = parameter(1 / (U * U * T), nonnegative=True)
    store = cycle(
        rate=forward * enzyme * donor * carnitine,
        per_cycle=[spend(1, donor), spend(1, carnitine), form(1, ester), form(1, free)],
        publish_extent=True,
    )
    recover = cycle(
        rate=reverse * enzyme * ester * free,
        per_cycle=[spend(1, ester), spend(1, free), form(1, donor), form(1, carnitine)],
        publish_extent=True,
    )


active = cell.stock(matrix, "active_crat", U)
ester = cell.stock(matrix, "acetylcarnitine", U)
start: dict[Stock, Quantity] = {active: 0 * U, ester: 0 * U}
transfer = CarnitineBuffer(enzyme=active, donor=acetyl_coa, carnitine=inner, ester=ester, free=coa)
supply = synthesis(active, 0 * U / T, source="Optional matrix isoform, no basal input.")
parts: tuple[Component, ...] = (
    supply, degradation(active, 0.1 / T, source="Assume slow loss over 4 T, mean lifetime 10 T."),
    RemodelerAccess(pool=inner).named("matrix_carnitine_access"), transfer,
)
