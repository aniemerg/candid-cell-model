"""Q8WY54. PMID 20801214 found increased AMPK alpha Thr172
phosphorylation with less PPM1E in HEK293. Select an effective
direct threonine hydrolysis rather than infer a site from the
generic serine reaction. Transfer the direction to the optional
alpha2-beta2-gamma1 cohort without assigning isoform specificity.
Buffer water and Mg/Mn. PMID 26542978 motivates AMP protection.

At fixed LKB1 and trimer input vary cytosolic PPM1E. Follow eEF2K
marking and PFKFB3 output. Keep active plus latent trimer constant.
Each reset returns one phosphate and permits another ATP-funded
priming event. Leave the separate gamma2 background unchanged.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l05_gamma1 import active, latent, atp_c, amp
from runs.contributions.l10_nak import phosphate_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class GammaOneReset(Component):
    source = (
        "Borrow gamma2 2 T unprotected lifetime at 1 U phosphatase and "
        "gamma1 AMP versus ATP occupancy. Neglect weaker ADP protection."
    )
    enzyme: Stock = reads_amount(U)
    trimer: Stock = reads_amount(U)
    basal: Stock = reads_amount(U)
    signal: Stock = reads_amount(U)
    competitor: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    activity = parameter(0.5 / (U * T), nonnegative=True)
    reset = cycle(
        rate=activity * enzyme * trimer * (0.5 * U + competitor) / (0.5 * U + competitor + signal),
        per_cycle=[move(1, trimer, basal), form(1, pi)], publish_extent=True,
    )


enzyme = cell.stock(cytosol, "cytosolic_active_ppm1e", U)
parts: tuple[Component, ...] = (
    GammaOneReset(enzyme=enzyme, trimer=active, basal=latent, signal=amp, competitor=atp_c, pi=phosphate_c),
    synthesis(enzyme, 0 * U / T, source="Optional cytosolic PPM1E delivery."),
    degradation(enzyme, 0.1 / T, source="Assume 10 T lifetime as for LKB1."),
)
start: dict[Stock, Quantity] = {enzyme: 0 * U}
