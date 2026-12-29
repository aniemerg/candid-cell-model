"""P28827 RHEA:10684. PMID 10753936 reports p120 association
and dephosphorylation by RPTPmu. Apply to the one-phosphotyrosine
CTNND1 tracer released by l09_cbll1. Assume released adaptor stays
accessible to the cytoplasmic face of the surface receptor. Return
it to l01_p120 without assigning phosphorylation-specific affinity.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l01_p120 import p120
from runs.contributions.l09_cbll1 import phosphop120
from runs.contributions.l10_nak import phosphate_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class JunctionRecovery(Component):
    source = (
        "Assume 1 U half-saturation of active receptor by mobile p120 "
        "and 2/T turnover for 1 U/T recovery at unit inputs, comparable "
        "to l01_p120 capture. Buffer water. Each recovered adaptor "
        "releases one phosphate. Receptor abundance includes localization."
    )
    receptor: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    adaptor: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    half = parameter(1 * U, within=(0.001, 1000))
    turnover = parameter(2 / T, nonnegative=True)
    recover = cycle(rate=turnover * receptor * substrate / (half + substrate),
                    per_cycle=[move(1, substrate, adaptor), form(1, pi)], publish_extent=True)


active = cell.stock(cytosol, "surface_active_ptprm", U)
recovery = JunctionRecovery(receptor=active, substrate=phosphop120, adaptor=p120, pi=phosphate_c)
parts: tuple[Component, ...] = (
    recovery,
    synthesis(active, 0.05 * U / T, source="Assume surface delivery supporting one active U."),
    degradation(active, 0.05 / T, source="Assume 20 T mean surface lifetime."),
)
start: dict[Stock, Quantity] = {active: 1 * U}
