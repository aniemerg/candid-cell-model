"""R-HSA-2408542. The enzymatic route to the selenopersulfide, which
l06_selenite_gsh named and left out, and which its own reference says
is slow.

That module takes dietary selenite through selenodiglutathione to the
selenopersulfide and on to hydrogen selenide, all non-enzymatically
with glutathione, and says plainly that "the NADPH-dependent
glutathione reductase route to the same intermediates is left out,
not set to zero". This file adds it: glutathione reductase reduces
selenodiglutathione with NADPH, giving the selenopersulfide and one
glutathione.

Björnstedt et al., J Biol Chem 267:8030 (1992), PMID 1569062, the
event's one reference: rat liver glutathione reductase does reduce
GS-Se-SG, but "only very slowly", with slow continued NADPH
oxidation. The efficient mammalian catalyst in that work is
thioredoxin reductase, from calf thymus, which reacts fast with
GS-Se-SG and then keeps oxidizing NADPH in an oxygen-dependent way,
and the same adduct oxidizes reduced thioredoxin better than insulin
disulfides do. No kinetic constants are given for either enzyme.

So the rate here is deliberately low. The turnover is a tenth of the
l06_gsr turnover on its proper substrate, an assumed factor standing
for "very slowly" with no measured ratio behind it; raise or lower it
if a rate is found. The Km terms are borrowed unchanged from l06_gsr
(0.4 U disulfide and 0.1 U NADPH, from the measured 72 and 18
micromolar of PMID 9631513 on the human erythrocyte enzyme at pH 7.4
and 37 C), which assumes the adduct is bound like GSSG; the 1992 work
gives no reason to think so beyond its being a glutathione disulfide.

What limits the step: selenodiglutathione, now drawn by this route
and by the non-enzymatic reduction of l06_selenite_gsh under the one
allocation that file declares; cytosolic NADPH, shared with
thioredoxin reductase, sepiapterin reductase and the rest; and the
cytosolic reductase itself, whose main job is returning GSSG to
glutathione, so selenium reduction and glutathione recycling draw on
one enzyme. What the product does next: the selenopersulfide
condenses with glutathione to hydrogen selenide, which SEPHS2
(l10_sephs2) activates for selenocysteine synthesis, so this is a
second, enzyme-dependent entry to the whole selenoprotein arm, faster
than the uncatalysed route only insofar as the enzyme is abundant.

Absorbed or unresolved: the efficient thioredoxin reductase route is
left open, not set to zero; this cell has TXNRD1 (l05_txnrd1) and
reduced thioredoxin, so it could be added, and on the 1992 evidence it
would dominate. The oxygen-dependent continued NADPH oxidation that
paper reports, which is redox cycling of selenium rather than a single
turnover, is not modeled, so one NADPH is spent per adduct here and no
futile cycle appears; nor is the inhibition of ribonucleotide
reductase by the adduct, or the oxidation of reduced thioredoxin by
it. Protons are buffered as in l06_gsr. Illustrative, not a
prediction.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l05_txnrd1 import nadp, nadph
from runs.contributions.l06_cth import gsh
from runs.contributions.l06_gsr import cyt_gsr
from runs.contributions.l06_selenite_gsh import conjugate, persulfide


class SelenodiglutathioneReduction(Component):
    source = (
        "PMID 1569062: rat liver glutathione reductase reduces "
        "GS-Se-SG only very slowly. Assume a tenth of the l06_gsr "
        "turnover on GSSG for that word, with no measured ratio, and "
        "borrow its Km terms unchanged (0.4 U disulfide, 0.1 U NADPH "
        "from PMID 9631513), assuming the adduct binds like GSSG. One "
        "NADPH per adduct, one selenopersulfide and one glutathione "
        "formed, the enzyme retained, protons buffered."
    )
    enzyme: Stock = reads_amount(U)
    adduct: Stock = reads_amount(U)
    persulfide: Stock = reads_amount(U)
    thiol: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    turnover = parameter(0.1 / T, nonnegative=True)
    reduce_adduct = cycle(
        rate=turnover * enzyme * adduct / (adduct + 0.4 * U) * donor / (donor + 0.1 * U),
        per_cycle=[spend(1, adduct), form(1, persulfide), form(1, thiol),
                   move(1, donor, spent)],
        publish_extent=True,
    )


# No new stock. The adduct and the selenopersulfide keep their owner
# and policies in l06_selenite_gsh, NADPH its share in l05_spr, and the
# reductase its supply and loss in l06_gsr, where it is read not drawn.
parts: tuple[Component, ...] = (
    SelenodiglutathioneReduction(enzyme=cyt_gsr, adduct=conjugate, persulfide=persulfide,
                                 thiol=gsh, donor=nadph,
                                 spent=nadp).named("l05_gsr_selenodiglutathione_reduction"),
)
start: dict[Stock, Quantity] = {}
