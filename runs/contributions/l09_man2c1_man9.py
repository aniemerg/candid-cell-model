"""R-HSA-6799545. MAN2C1 takes free Man9GlcNAc down to Man5GlcNAc.

The Reactome reaction has MAN2C1 (Q9NTJ4) hydrolyse GlcNAc(Man)9 to
GlcNAc(Man)5. Its reference, PMID 16848760 (Suzuki et al. 2006, abstract
read), shows the human enzyme is mostly cytosolic in HEK-293 cells, that
its activity is raised by cobalt as for other animal cytosolic
alpha-mannosidases, and that silencing it changes both the amount and the
structure of the free oligosaccharides that gather in the cytosol. The
authors present PNGase, endo-beta-N-acetylglucosaminidase and this
alpha-mannosidase as a non-lysosomal route for N-glycans and say the
mechanism and importance are still open.

The cell had both ends and not the middle. l02_engase cleaves the chitobiose
core of free glycans and of N-GlcNAc proteins and puts the product in
free_high_mannose_gn1, which nothing consumed. l02_man2c1 starts from a
short branched Man3GlcNAc whose origin its own note calls unresolved, and
takes it to Man2 and Man1 while releasing free mannose. This reaction is
the link: one lumped step removes four mannoses from the high-mannose
GlcNAc1 glycan and leaves Man5GlcNAc.

What limits it and what the product is used for. The enzyme, which is one
cytosolic MAN2C1 pool: the long glycan now sits in the same denominator as
Man3 and Man2, so each slows the others, and a pulse of ENGASE product
holds up the short-glycan branches. The four mannoses go to the same free
D-mannose pool, so HK1 traps more of them into mannose 6-phosphate for MPI
and glycolysis, which is the next use of the product and was previously
reachable only from the short glycan.

Not represented: the cobalt dependence, since no cytosolic cobalt pool
exists; transport of Man5GlcNAc into the lysosome, which PMC2132453 (cited
in l02_man2c1 and not re-read here) describes as a transport intermediate
in HepG2 cells, so the Man5 product is a dead end for now and does not
feed the Man3 branch; and which four of the nine mannoses go, since the
order and linkage preference are not resolved here.

Both the glycan and ENGASE activity need a supply that is zero by default,
so the default cell is unchanged. Compare Man5GlcNAc, free mannose, Man6P
and the Man3 branch across an ENGASE substrate pulse. Count four mannose
per glycan converted. Implemented, not executed.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l02_engase import gn1
from runs.contributions.l02_man2c1 import active, sugar, three, two
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class LongGlycanTrimming(Component):
    source = (
        "R-HSA-6799545 and PMID 16848760, which give the conversion and no "
        "rate. Reuse the l02_man2c1 competition exactly: 1/T turnover at "
        "unit enzyme with a 1 U midpoint shared with the Man3 and Man2 "
        "branches, assuming equal apparent affinity for a nine-mannose and "
        "a three-mannose glycan, which was not measured. The four alpha-1,2 "
        "removals are lumped into one step, so this rate stands for the "
        "whole run rather than for one cleavage and the intermediates are "
        "not counted. Water buffered."
    )
    enzyme: Stock = reads_amount(U)
    glycan: Stock = reads_amount(U)
    trimmed: Stock = reads_amount(U)
    three: Stock = reads_amount(U)
    two: Stock = reads_amount(U)
    sugar: Stock = reads_amount(U)
    turnover = parameter(1 / T, nonnegative=True)
    half = parameter(1 * U, within=(0.001, 1000))
    trim = cycle(rate=turnover * enzyme * glycan / (half + glycan + three + two),
                 per_cycle=[move(1, glycan, trimmed), form(4, sugar)], publish_extent=True)


# MAN2C1 is read and kept. The free glycan had no other consumer and the
# mannose pool and the short glycans keep their owner in l02_man2c1 and
# l02_engase. Only the Man5 product is declared here.
trimmed = cell.stock(cytosol, "free_man5_glcnac", U)
parts: tuple[Component, ...] = (
    LongGlycanTrimming(enzyme=active, glycan=gn1, trimmed=trimmed, three=three, two=two,
                       sugar=sugar).named("l09_man2c1_man9_to_man5"),
)
start: dict[Stock, Quantity] = {trimmed: 0 * U}
