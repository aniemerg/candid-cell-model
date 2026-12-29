"""R-HSA-9024872. GPX1 finishes the double oxygenation of DHA to PDX.

l10_alox15_protectin lets ALOX15 oxygenate 17S-HpDHA a second time and
leaves the product as a hydroperoxide pool. Here GPX1 reduces it to
protectin DX and its dihydroxy isomers. Supply free DHA and compare
the PDX pool and glutathione use as GPX1 or glutathione varies. The
reduction takes four glutathione for the two hydroperoxide groups and
hands two GSSG to GSR, on top of what the maresin and protectin
peroxides already draw. Each DHA chain stays counted once. GPX1 is
retained. Without the second oxygenation nothing is reduced.
Implemented and parse-checked only. Not run.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l06_alox15 import gpx1, gsh, gssg
from runs.contributions.l10_alox15_protectin import twice
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class DoublePeroxideReduction(Component):
    source = (
        "Reactome R-HSA-9024872 with P16050. Chen et al. 2009 FEBS "
        "Lett 583:3478 (PMID 19818771): PDX is 10(S),17(S)-dihydroxy-"
        "docosahexaenoic acid, a double lipoxygenation product by "
        "18-O labeling, made with the soybean enzyme. Tsai et al. "
        "2021 (PMID 34029049), human 15-LOX-1: the share of 17S-HpDHA "
        "turnover that is oxygenated again, already in "
        "l10_alox15_protectin. Neither measures the reduction. "
        "Borrowed: the l06_alox15 GPX1 coefficient 0.15/(U² T) for "
        "free fatty hydroperoxides. "
        "Assumed: both hydroperoxide groups are reduced in one lumped "
        "step whose rate is set by one glutathione encounter, so four "
        "glutathione are spent per chain. PDX and the other dihydroxy "
        "isomers stay pooled. No receptor or platelet effect is "
        "represented, and PDX has no consumer yet."
    )
    reductase: Stock = reads_amount(U)
    peroxide: Stock = reads_amount(U)
    diol: Stock = reads_amount(U)
    reduced: Stock = reads_amount(U)
    oxidized: Stock = reads_amount(U)
    removal = parameter(0.15 / (U * U * T), nonnegative=True)
    reduce = cycle(
        rate=removal * reductase * peroxide * reduced,
        per_cycle=[move(1, peroxide, diol), spend(4, reduced), form(2, oxidized)],
        publish_extent=True,
    )


pdx = cell.stock(cytosol, "protectin_dx_and_dihdha_isomers", U)
parts: tuple[Component, ...] = (
    DoublePeroxideReduction(reductase=gpx1, peroxide=twice, diol=pdx, reduced=gsh,
                            oxidized=gssg).named("l10_gpx1_pdx_reduction"),
)
start: dict[Stock, Quantity] = {pdx: 0 * U}
