"""Context-dependent PTPN23 activity at junctional FYN.

Q9H3S7, RHEA:10684. PMID 19340315 found no detectable activity on
a small-molecule substrate and phosphoinositides. PMC5710140 supports
FYN activation-loop dephosphorylation in a different cellular context.
Represent the latter as an optional effective reaction, with no basal
activity assumed for other substrates. Existing active FYN represents
the pY420 pool. No inference of direct catalysis across all contexts.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_nak import phosphate_c
from runs.contributions.l10_nephrin import fyn
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class FynInactivation(Component):
    source = (
        "Assume cytosolic access, buffered water and one phosphate per "
        "active FYN. At 1 U competent PTPN23 set a synthetic hazard "
        "matching FYN retirement to resolve both routes over the pulse. "
        "No reactivation outside the existing active FYN input."
    )
    phosphatase: Stock = reads_amount(U)
    active: Stock = reads_amount(U)
    inactive: Stock = reads_amount(U)
    phosphate: Stock = reads_amount(U)
    hydrolysis = parameter(0.1 / (U * T), nonnegative=True)
    reset = cycle(rate=hydrolysis * phosphatase * active,
                  per_cycle=[move(1, active, inactive), form(1, phosphate)], publish_extent=True)


competent = cell.stock(cytosol, "fyn_competent_ptpn23", U)
inactive = cell.stock(cytosol, "junction_fyn_dephosphorylated", U)
route = FynInactivation(phosphatase=competent, active=fyn, inactive=inactive, phosphate=phosphate_c)
parts: tuple[Component, ...] = (
    route, Access(pool=fyn).named("fyn_access"),
    synthesis(competent, 0 * U / T, source="Optional preactivated PTPN23 pulse only."),
    degradation(competent, 0.1 / T, source="Borrow junctional FYN turnover scale."),
    degradation(inactive, 0.1 / T, source="Match active FYN loss."),
)
# Compare nephrin phosphorylation or CDH1 priming at fixed FYN input.
# Active plus inactive changes only through effective supply and loss.
start: dict[Stock, Quantity] = {competent: 0 * U, inactive: 0 * U}
