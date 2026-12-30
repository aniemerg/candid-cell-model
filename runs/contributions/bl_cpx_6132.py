'Human Complex Portal CPX-6132, complex-9606.tsv line 685. TIM8B-TIM13 mitochondrial intermembrane space protein transporter complex. TIMM8B Q9Y5J9 x3, TIMM13 Q9Y5L4 x3. ECO:0005546(biological system reconstruction evidence based on paralogy evidence used in manual assertion).'

# Only free chaperone rings can disassemble. Each event releases three of each constituent.
# Matrix indexing represents the intermembrane space as in l02_timm8a. Free chains are
# competent for reassembly. The complementary TIMM8 paralog competes for the same TIMM13.
# TIMM8B-assembled rings feed the existing COX2 route. PMC10398661 motivates distinct assembly
# roles. No interchangeable carrier preference is inferred. Keep the original empty TIMM8B ring
# start.
# Niu et al. 2022 doi:10.15252/msb.202210947 EV2 Tab3 rows 2403, 10402, 10408 (CC BY 4.0).
# Three primary human hepatocyte whole-cell medians by diploid ruler are 675399 TIMM8A, 207795
# TIMM8B and 981687 TIMM13 copies. Subcellular distribution and free fractions are unknown.
# Retain the local scale of 8850000 molecules/U and ten minutes/T used for citrin delivery.
# Mathieson et al. 2018 doi:10.1038/s41467-018-03106-1 Supplementary Data 2 row 4875 (CC BY
# 4.0), two non-dividing primary human hepatocyte TIMM13 half-lives 82.543 h and 78.096 h. Use
# 80.3195 h and ln(2)/(6 times hours) per T as an assumed loss proxy for unbound TIMM8B alone.
# The TIMM13 loss remains with its owner.
# Assume first-order ring reversal and lump assembly into an effective two-input encounter. No
# six-body rate law, resolved intermediates or measured in vivo exchange kinetics are implied.
# New TIMM8B starts as a fraction of whole-cell abundance. At the full estimate at most 69265
# TIMM8B rings could form from that chain. Available TIMM13 can lower this bound.
# At equal free amounts the encounter law gives half the scarce-input limit above the
# one-molecule floor.

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.nuclear_inventory import cell
from runs.expression_inventory import matrix
from runs.contributions.l09_turnover import Access
from runs.protein_turnover import degradation, synthesis
from runs.contributions.l02_timm8b import available as ring
from runs.contributions.bl_cpx_6131 import timm13


class RingExchange(Component):
    source = 'Human Complex Portal CPX-6132, complex-9606.tsv line 685. TIM8B-TIM13 mitochondrial intermembrane space protein transporter complex. TIMM8B Q9Y5J9 x3, TIMM13 Q9Y5L4 x3. ECO:0005546(biological system reconstruction evidence based on paralogy evidence used in manual assertion). Assumed rates in U and T.'
    subunit: Stock = reads_amount(U)
    timm13: Stock = reads_amount(U)
    ring: Stock = reads_amount(U)
    association = parameter(0.1 / T, nonnegative=True)
    dissociation = parameter(0.01 / T, nonnegative=True)
    assemble = cycle(
        rate=association * subunit * timm13 / (3 * (subunit + timm13 + 1 * U / 8850000)),
        per_cycle=[spend(3, subunit), spend(3, timm13), form(1, ring)], publish_extent=True,
    )
    separate = cycle(
        rate=dissociation * ring,
        per_cycle=[spend(1, ring), form(3, subunit), form(3, timm13)], publish_extent=True,
    )


subunit = cell.stock(matrix, "ims_free_timm8b", U)
parts: tuple[Component, ...] = (
    RingExchange(subunit=subunit, timm13=timm13, ring=ring).named("cpx_6132_ring_exchange"),
    Access(pool=subunit).named("cpx_6132_free_timm8b_access"),
    synthesis(subunit, 0 * U / T, source="Finite cohort. No additional import during this pulse."),
    degradation(subunit, 0.001438312366 / T, source="Borrowed TIMM13 free loss proxy in 1/T."),
)
start: dict[Stock, Quantity] = {
    subunit: (0.6 * 207795 / 8850000) * U,
}
