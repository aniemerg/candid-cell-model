"""Q9Y6R1 RHEA:72215. Stimulated secretory duct context,
doi:10.1152/physrev.00011.2011. Assume basolateral NBCe1-B
moves two bicarbonate equivalents per Na. Treat the common bath
as serosal. No renal stoichiometry or transepithelial flux inferred.

Compare CAD bicarbonate use and sodium pump turnover with NBCn1
at equal initial bath amounts. Every net inward unit adds two
base units and one Na, with one net negative charge entering.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l02_slc4a7 import outside
from runs.contributions.l10_nak import sodium_in, sodium_out
from runs.contributions.l11_aqp6 import bicarbonate
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class DuctBaseEntry(Component):
    source = (
        "Equal accessible volumes. Scale low-occupancy forward flux "
        "to NBCn1 base uptake of 0.5 U/T at 3 U Na, 1 U base and "
        "1 U carrier at zero potential. Outward bias exp(-F Vm/RT) "
        "for inside-minus-outside Vm. Default 1 for voltage clamp "
        "at zero, with membrane charge compensated externally."
    )
    carrier: Stock = reads_amount(U)
    ni: Stock = reads_amount(U)
    no: Stock = reads_amount(U)
    bi: Stock = reads_amount(U)
    bo: Stock = reads_amount(U)
    bias = parameter(1, within=(0.001, 1000))
    activity = parameter(1 / (12 * U * U * U * T), nonnegative=True)
    inward = cycle(rate=activity * carrier * no * bo * bo,
                   per_cycle=[move(1, no, ni), move(2, bo, bi)], publish_extent=True)
    outward = cycle(rate=activity * bias * carrier * ni * bi * bi,
                    per_cycle=[move(1, ni, no), move(2, bi, bo)], publish_extent=True)


active = cell.stock(cytosol, "basolateral_nbce1b", U)
route = DuctBaseEntry(carrier=active, ni=sodium_in, no=sodium_out, bi=bicarbonate, bo=outside)
parts: tuple[Component, ...] = (
    route,
    synthesis(active, 0 * U / T, source="Optional activated duct cohort."),
    degradation(active, 0.1 / T, source="Borrow NBCn1 lifetime. Hepatocyte hours lack a T mapping."),
)
start: dict[Stock, Quantity] = {active: 0 * U}
