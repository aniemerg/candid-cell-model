"""Finite fructose pulse feeding l10_aldob and competing with aminoacylation.

P50053 GO:0004454. Human UniProt P50053 kinetics at 25 C give a fructose
Km of 0.8 mM. Borrow saturation for a high-affinity KHK cohort with the
illustrative mapping 1 U fructose to 1 mM at fixed volume. No conversion
from seconds to T. Cytosolic ATP is shared with l06_aars1, so use its
charged tRNA output under positive alanine and tRNA supply as readout.
"""

from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend,
)
from runs.contributions.l10_aldob import f1p
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class FructoseEntry(Component):
    source = (
        "Assume separable substrate saturation, buffered Mg and one ATP "
        "spent per fructose. Assume half response at 0.5 U ATP and turnover "
        "of 1/T comparable to ALDOB."
    )
    enzyme: Stock = reads_amount(U)
    sugar: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    turnover = parameter(1 / T, nonnegative=True)
    km = parameter(0.8 * U, within=(0.001, 1000))
    atp_half = parameter(0.5 * U, within=(0.001, 1000))
    phosphorylate = cycle(
        rate=turnover * enzyme * sugar / (km + sugar) * donor / (atp_half + donor),
        per_cycle=[spend(1, sugar), spend(1, donor), form(1, spent), form(1, product)],
        publish_extent=True,
    )


active = cell.stock(cytosol, "active_khk_c", U)
fructose = cell.stock(cytosol, "fructose", U)
reaction = FructoseEntry(enzyme=active, sugar=fructose, product=f1p, donor=atp_c, spent=adp_c)
# Start with one illustrative pulse slightly above half saturation.
parts: tuple[Component, ...] = (
    reaction,
    synthesis(active, 0.1 * U / T, source="Assume balanced maturation at 1 U active enzyme."),
    degradation(active, 0.1 / T, source="Illustrative mean active lifetime 10 T."),
)
start: dict[Stock, Quantity] = {active: 1 * U, fructose: 1 * U}
