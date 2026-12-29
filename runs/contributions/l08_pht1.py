"""Human-GEM MAR07101. Select SLC15A4 (PHT1) in lysosomes.
PMC11275134 Fig 5, PHT1-GFP lysosomal preparations, apparent
histidine Km 4.9 ± 1.1 mM by SSME. Use this context in preference
to low micromolar estimates from surface assays. Assume 1 mM/U
in the lumen and a permissive acidic range without predicting pH.

Compare HARS1 substrate and acid recovery after a fixed luminal
histidine pulse with and without active PHT1. Follow the amino
acid across compartments and one displaced proton per release.
MAR06872 adds optional luminal carnosine to compete for this site
and feed CARNMT1. PMID 16289537, COS-7 expression evidence for
uptake. Assume the same midpoint and proton charge for the peptide
as for histidine. Lysosomal peptide affinity remains unresolved.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l08_zinc import acid, displaced, lysosome
from runs.contributions.l11_carns1 import his, carnosine
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class PhtRelease(Component):
    source = (
        "Assume forward transport only during initial acid drive, "
        "competitive peptide occupancy and independent acid permission at "
        "1 U midpoint. Borrow PAT1 1/T limiting turnover per site."
    )
    carrier: Stock = reads_amount(U)
    lumen: Stock = reads_amount(U)
    cyt: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    returned: Stock = reads_amount(U)
    peptide: Stock = reads_amount(U)
    intact: Stock = reads_amount(U)
    kp = parameter(4.9 * U, within=(0.001, 1000))
    turnover = parameter(1 / T, nonnegative=True)
    half = parameter(4.9 * U, within=(0.001, 1000))
    _capacity = turnover * carrier * donor / (1 * U + donor)
    _available = _capacity / (1 + lumen / half + peptide / kp)
    recover = cycle(
        rate=_available * peptide / kp,
        per_cycle=[move(1, peptide, intact), move(1, donor, returned)], publish_extent=True,
    )
    deliver = cycle(
        rate=_available * lumen / half,
        per_cycle=[move(1, lumen, cyt), move(1, donor, returned)], publish_extent=True,
    )


active = cell.stock(lysosome, "active_slc15a4", U)
lumen = cell.stock(lysosome, "histidine", U)
peptide = cell.stock(lysosome, "carnosine", U)
route = PhtRelease(carrier=active, lumen=lumen, cyt=his, donor=acid, returned=displaced,
                   peptide=peptide, intact=carnosine)
parts: tuple[Component, ...] = (
    route,
    synthesis(active, 0 * U / T, source="Optional localized PHT1 pulse."),
    degradation(active, 0.05 / T, source="Match synthetic lysosomal PAT1 lifetime."),
)
start: dict[Stock, Quantity] = {active: 0 * U, lumen: 0 * U, peptide: 0 * U}
