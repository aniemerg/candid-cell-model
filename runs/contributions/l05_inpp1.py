"""R-HSA-1855232. INPP1 takes the 1-phosphate off Ins(1,3,4)P3, which
in this cell is also the molecule that switches the ITPK1 phosphatase
on.

The enzyme was already here. l10_inpp1 takes Ins(1,4)P2 to Ins(4)P
with INPP1 and says in its own source that it excludes Ins(1,3,4)P3
from that Ins(1,4,5)P3-derived cohort. This file adds the excluded
substrate on the same enzyme pool, which l10_inpp1 owns and supplies,
so the two substrates now compete for one phosphatase instead of each
having its own: with Ins(1,3,4)P3 present, less INPP1 is turning over
Ins(1,4)P2, so less Ins(4)P reaches IMPA1 and more PAP is left for
BPNT1, which is the comparison that file sets up.

Ins(1,3,4)P3 sits at a junction here. l10_itpk1_branch makes it from
Ins(1,3,4,5)P4 after INPP5A, and phosphorylates it back at position 5
or at position 6; l10_itpk1_return hands it the 1-phosphate that ITPK1
pulls off Ins(1,3,4,5,6)P5; and l05_ip4_chloride has it activate that
same removal, which is the finding of Ho and Shears (PMID 11909533).
Nothing removed it. INPP1 (P49441) is the inositol polyphosphate
1-phosphatase that does, giving Ins(3,4)P2 and one phosphate, and this
file adds it. The event's reference is PMID 8390685, and the enzyme is
2.84e4 copies per hepatocyte (PMID 35579278, EV2 Tab3 row 4459), of
record and not mapped to U, and it belongs to the one pool.

Enzyme and form: the cytosolic 1-phosphatase, read and retained, with
magnesium and water buffered as elsewhere in this cell. What
distinguishes the changed form, and it is the point of adding this
step: Ins(1,3,4)P3 spent here is Ins(1,3,4)P3 that no longer activates
the ITPK1 1-phosphatase, so less Ins(3,4,5,6)P4 accumulates and the
chloride conductance of l05_ip4_chloride is restrained less; it is
also one fewer acceptor for the phosphate ITPK1 carries on its bound
nucleotide, and one fewer substrate for the two kinase branches that
return it to Ins(1,3,4,5)P4 or Ins(1,3,4,6)P4. So this is the
off-switch for the arm that sets the chloride restraint, and it
competes with three existing reactions for the same pool, which keeps
its one allocation in l10_itpk1_branch.

Absorbed or unresolved: Ins(3,4)P2 is a new pool with no consumer,
since the phosphatases that would take it further are not in this
cell; that is left open rather than discarded, and it is the honest
end of this branch for now. INPP1 is the enzyme lithium inhibits, and
no lithium or inhibitor is modeled. No rate or Km is taken from the
1993 reference; the turnover is the cell's unit-input scale with a
1 U half-saturation, the convention the neighbouring inositol
phosphatases use, and the supply and lifetime are the usual assumed
balances. Illustrative, not a prediction.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l10_inpp1 import active as enzyme
from runs.contributions.l10_itpk1_branch import three
from runs.contributions.l10_nak import phosphate_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class OnePhosphateRemoval(Component):
    source = (
        "Reactome R-HSA-1855232 with P49441 and PMID 8390685. One "
        "phosphate released per molecule, the enzyme retained, "
        "magnesium and water buffered. Borrow the l10_inpp1 law "
        "unchanged, its 1/T maximum and its 11.25 U midpoint, which "
        "that file takes from the calf brain Km of 4.5 micromolar "
        "(PMID 2824473) at 0.4 micromolar per U. No Ins(1,3,4)P3 "
        "constant is reported, so equal affinity for the two "
        "substrates is assumed; a measured one would change the split "
        "between them."
    )
    enzyme: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    turnover = parameter(1 / T, nonnegative=True)
    half = parameter(11.25 * U, within=(0.001, 1000))
    remove = cycle(
        rate=turnover * enzyme * substrate / (half + substrate),
        per_cycle=[move(1, substrate, product), form(1, pi)],
        publish_extent=True,
    )


product = cell.stock(cytosol, "inositol_3_4_bisphosphate", U)
parts: tuple[Component, ...] = (
    OnePhosphateRemoval(enzyme=enzyme, substrate=three, product=product,
                        pi=phosphate_c).named("l05_inpp1_one_phosphate_removal"),
    # The enzyme is read, not drawn, and its one declaration, supply and
    # lifetime stay in l10_inpp1. Ins(1,3,4)P3 keeps the one allocation
    # of l10_itpk1_branch, which this change makes a fourth demand on;
    # the product is only formed here and phosphate keeps its owner.
)
start: dict[Stock, Quantity] = {product: 0 * U}
