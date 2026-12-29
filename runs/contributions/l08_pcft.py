"""MAR06893. Select human SLC46A1 Q86T92, brush border cohort
separate from recycling-endosome PCFT. PMID 17475902 human PCFT
in HEK293 at pH 5.5, folate apparent Km 1.67 µM. Use the RFC
bath 1 µM/U and oxidized folic acid. Acidic initial uptake with
negligible backflow. Keep the neutral-pH RFC cohort off here.

Compare DHFR substrate and remaining extracellular acid equivalents
as apical PCFT varies. Include FOLR1-bound and endosomal folate if
present. Count one proton transferred per folate per Human-GEM.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l08_rfc import acid_out, folate
from runs.contributions.l10_mct1 import h_in, h_out
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class ApicalFolate(Component):
    source = (
        "Borrow endosomal PCFT 1/T turnover and 1 U acid midpoint. "
        "Use finite proton availability at fixed buffered pH."
    )
    carrier: Stock = reads_amount(U)
    bath: Stock = reads_amount(U)
    cyt: Stock = reads_amount(U)
    ho: Stock = reads_amount(U)
    hi: Stock = reads_amount(U)
    half = parameter(1.67 * U, within=(0.001, 1000))
    turnover = parameter(1 / T, nonnegative=True)
    uptake = cycle(rate=turnover * carrier * bath / (half + bath) * ho / (1 * U + ho),
                   per_cycle=[move(1, bath, cyt), move(1, ho, hi)], publish_extent=True)


active = cell.stock(cytosol, "apical_slc46a1", U)
parts: tuple[Component, ...] = (
    ApicalFolate(carrier=active, bath=acid_out, cyt=folate, ho=h_out, hi=h_in),
    synthesis(active, 0 * U / T, source="Optional jejunal surface cohort."),
    degradation(active, 0.1 / T, source="Borrow 10 T endosomal PCFT residence."),
)
start: dict[Stock, Quantity] = {active: 0 * U}
