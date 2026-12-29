"""R-HSA-9020273. The peroxidase this reduction should have: GPX4, the
lipid hydroperoxide selenoenzyme, beside the GPX1 standing in for it.

l10_alox15_protectin makes 17(S)-HpDHA from free DHA with ALOX15 and
reduces it to 17(S)-HDHA, and for the reductase it uses GPX1, the one
glutathione peroxidase this cell had, which l05_eefsec builds by
selenocysteine insertion. The event names GPX4, the peroxidase whose
substrates are lipid hydroperoxides rather than hydrogen peroxide,
and that is what this file adds, on the same substrate and with the
same glutathione cost. The event's references are PMID 8605014 and
PMID 24170573.

What limits the step: the 17(S)-HpDHA that ALOX15 makes, now drawn by
three demands under the one allocation that file declares, its own
epoxidation to the protectin epoxide and reduction by either
peroxidase; cytosolic glutathione, two per peroxide, shared with the
conjugating, glyoxalase and selenium routes; and the two peroxidases
themselves. Which of them does the work is the point of adding the
second: with GPX4 present the peroxide is cleared without drawing on
the GPX1 that the cell also uses against hydrogen peroxide.

What the product does next: 17(S)-HDHA is the poor substrate that
file names, so reduction diverts the peroxide away from the epoxide
and therefore away from protectin D1 and its diol isomers. The free
DHA behind all of it, which that module says has no modeled source,
now has one: the peroxisomal beta-oxidation turn of l10_dha with the
thioesterase and export of l05_dha_release.

Supply of the enzyme, and what that absorbs: GPX4 is a selenoprotein,
so its synthesis needs the selenocysteine-tRNA, EEFSEC and
selenophosphate machinery that l05_eefsec resolves for GPX1 and that
l06_selenite_gsh and l05_gsr_selenodiglutathione feed with reduced
selenium. Here it arrives through a plain balanced supply instead,
which absorbs that whole route: a full treatment would run GPX4
through the same Sec-insertion components as GPX1, where the two
would compete for Sec-tRNA and ribosomes, and that is left open
rather than set to zero. The supply is off by default so the cell
behaves as before until GPX4 is given.

Absorbed or unresolved: the selenocysteine active site, the reported
requirement for a thiol other than glutathione in some assays and the
membrane-bound and mitochondrial forms of GPX4 are not resolved; one
cytosolic activity stands for them. The 14(S)-HpDHA pool that ALOX15
also makes and that l10_alox12_maresin turns into the maresin epoxide
is left to that module's own reductase, not taken here, so GPX4 acts
on one peroxide only, which understates a peroxidase of broad lipid
specificity. The rate and the two-glutathione stoichiometry are
borrowed unchanged from the GPX1 reduction in l10_alox15_protectin,
0.15/(U² T) at unit reductase, peroxide and thiol, with no measured
constant for either enzyme on this substrate. Illustrative, not a
prediction.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l06_cth import gsh
from runs.contributions.l06_gsr import gssg
from runs.contributions.l10_alox15_protectin import hdha, hpdha
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class LipidPeroxideReduction(Component):
    source = (
        "Reactome R-HSA-9020273 with GPX4, whose substrates are lipid "
        "hydroperoxides. Borrow the GPX1 reduction of "
        "l10_alox15_protectin unchanged: 0.15/(U² T) at unit "
        "reductase, peroxide and thiol, two glutathione spent per "
        "peroxide and one disulfide formed, no pyridine nucleotide "
        "moved here, water and protons buffered. The enzyme is "
        "retained."
    )
    reductase: Stock = reads_amount(U)
    peroxide: Stock = reads_amount(U)
    alcohol: Stock = reads_amount(U)
    reduced: Stock = reads_amount(U)
    oxidized: Stock = reads_amount(U)
    removal = parameter(0.15 / (U * U * T), nonnegative=True)
    reduce_peroxide = cycle(
        rate=removal * reductase * peroxide * reduced,
        per_cycle=[move(1, peroxide, alcohol), spend(2, reduced), form(1, oxidized)],
        publish_extent=True,
    )


active = cell.stock(cytosol, "active_gpx4", U)
parts: tuple[Component, ...] = (
    LipidPeroxideReduction(reductase=active, peroxide=hpdha, alcohol=hdha, reduced=gsh,
                           oxidized=gssg).named("l05_gpx4_hpdha_reduction"),
    # The peroxide keeps the one allocation of l10_alox15_protectin,
    # glutathione the one in l06_cth and the alcohol its owner. Only the
    # enzyme is declared here.
    synthesis(active, 0 * U / T, source=(
        "Optional supply, off by default, absorbing the selenocysteine "
        "insertion route that l05_eefsec resolves for GPX1. No "
        "Translation makes it here."
    )),
    degradation(active, 0.1 / T, source=(
        "Assume a 10 T lifetime, the cell's usual scale for a soluble "
        "enzyme. No half-life estimate was supplied."
    )),
)
start: dict[Stock, Quantity] = {active: 0 * U}
