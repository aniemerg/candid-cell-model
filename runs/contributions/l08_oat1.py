"""MAR10464. Model the basolateral leg in a renal proximal tubule
only. PMC8538816 human proximal tubule model distinguishes free
from albumin-bound indoxyl sulfate. Start with the free fraction
alone. No apical excretion, albumin exchange or whole-organ inference.

Compare BBOX1 and sodium pump demand at fixed organic anion
supply with and without NaDC3 recycling. Each OAT1 entry returns
one AKG to interstitium. Capturing that AKG again through NaDC3
imports three Na. Track sulfate ester across both faces, counting
independent SULT1A1 production separately.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l05_indoxyl import sulfate
from runs.contributions.l08_nadc3 import akg, akg_out
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class RenalAnionExchange(Component):
    source = (
        "Human-GEM 2.2 one-for-one exchange in the inward organic anion "
        "regime. Human OAT1 inhibition Ki 22.7 micromolar (PMID 12679137) "
        "is not a transport Km. Assume 1 U midpoints for both substrates "
        "and independent occupancy factors at 1/T matched NaDC3 scale."
    )
    carrier: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    inside: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    returned: Stock = reads_amount(U)
    half = parameter(1 * U, within=(0.001, 1000))
    keto_half = parameter(1 * U, within=(0.001, 1000))
    turnover = parameter(1 / T, nonnegative=True)
    uptake = cycle(
        rate=turnover * carrier * free / (half + free) * donor / (keto_half + donor),
        per_cycle=[move(1, free, inside), move(1, donor, returned)], publish_extent=True,
    )


active = cell.stock(cytosol, "basolateral_slc22a6", U)
bath = cell.stock(cytosol, "outside_free_indoxyl_sulfate", U)
parts: tuple[Component, ...] = (
    RenalAnionExchange(carrier=active, free=bath, inside=sulfate, donor=akg, returned=akg_out),
    synthesis(active, 0 * U / T, source="Optional basolateral renal delivery."),
    degradation(active, 0.1 / T, source="Borrow assumed NaDC3 10 T residence."),
)
start: dict[Stock, Quantity] = {active: 0 * U, bath: 0 * U}
