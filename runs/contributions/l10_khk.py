"""Finite fructose pulse feeding l10_aldob and competing with aminoacylation.

P50053 GO:0004454. Human UniProt P50053 kinetics at 25 C give a fructose
Km of 0.8 mM. Borrow saturation for a high-affinity KHK cohort with the
illustrative mapping 1 U fructose to 1 mM at fixed volume. No conversion
from seconds to T. Cytosolic ATP is shared with l06_aars1, so use its
charged tRNA output under positive alanine and tRNA supply as readout.

MAR04310. Include optional D-tagatose at the same active sites.
IUBMB EC 2.7.1.3 lists this ketose and Sánchez et al. (1971)
report fructokinase-dependent 1-phosphorylation. Assume a twofold
higher midpoint than fructose at matched maximal rate, pending
human KHK-C kinetics. Both C6 products compete at ALDOB. Only the
fructose product enters the existing GCKR regulation.
"""

from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend,
)
from runs.contributions.l10_aldob import f1p, tag1p
from runs.contributions.l09_turnover import Access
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
    epimer: Stock = reads_amount(U)
    tag_p: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    turnover = parameter(1 / T, nonnegative=True)
    km = parameter(0.8 * U, within=(0.001, 1000))
    atp_half = parameter(0.5 * U, within=(0.001, 1000))
    tag_km = parameter(1.6 * U, within=(0.001, 1000))
    _capacity = turnover * enzyme * donor / (atp_half + donor) / (1 + sugar / km + epimer / tag_km)
    tagatose = cycle(rate=_capacity * epimer / tag_km,
                     per_cycle=[spend(1, epimer), spend(1, donor), form(1, spent), form(1, tag_p)],
                     publish_extent=True)
    phosphorylate = cycle(
        rate=_capacity * sugar / km,
        per_cycle=[spend(1, sugar), spend(1, donor), form(1, spent), form(1, product)],
        publish_extent=True,
    )


active = cell.stock(cytosol, "active_khk_c", U)
fructose = cell.stock(cytosol, "fructose", U)
tagatose = cell.stock(cytosol, "d_tagatose", U)
reaction = FructoseEntry(enzyme=active, sugar=fructose, product=f1p, donor=atp_c, spent=adp_c,
                         epimer=tagatose, tag_p=tag1p)
# Start with one illustrative pulse slightly above half saturation.
parts: tuple[Component, ...] = (
    reaction,
    # KHK here and the GLUT2 exit of l08_glut2 both draw this pool.
    Access(pool=fructose).named("cytosolic_fructose_access"),
    synthesis(active, 0.1 * U / T, source="Assume balanced maturation at 1 U active enzyme."),
    degradation(active, 0.1 / T, source="Illustrative mean active lifetime 10 T."),
)
start: dict[Stock, Quantity] = {active: 1 * U, fructose: 1 * U, tagatose: 0 * U}
