"""R-HSA-1855219. The 1-phosphatase has an activator, and its product
has a job: Ins(3,4,5,6)P4 holds a chloride channel shut.

The reaction itself is in the cell. l10_itpk1 runs the forward
1-kinase on Ins(3,4,5,6)P4 and says it assumes negligible reverse
transfer, and l10_itpk1_return then supplies that reverse: ITPK1
takes the 1-phosphate off Ins(1,3,4,5,6)P5 onto its bound ADP, so no
free phosphate is made, and either releases ATP or hands the
phosphate to Ins(1,3,4)P3. That is a better account of the chemistry
than a plain phosphatase. Two things in this event's own reference
were still missing, and this file adds both.

Ho et al., Curr Biol 12:477 (2002), PMID 11909533, the event's one
reference, epithelial monolayers: Ins(3,4,5,6)P4 is made by the
Ins(1,3,4,5,6)P5 1-phosphatase activity of the enzyme previously
described as the Ins(3,4,5,6)P4 1-kinase, so one protein runs both
directions. Ins(1,3,4)P3 is an activator of the 1-phosphatase, which
they explain with a ligand-binding model rather than as competition
for the kinase. And the point of the product: Ins(3,4,5,6)P4
regulates chloride channel conductance, which bears on salt and
fluid secretion, cell volume and excitability; raising it by stable
overexpression inhibited secretion in those monolayers.

First addition, at its source: l10_itpk1_return took Ins(1,3,4)P3
only as a phosphate acceptor, with no term for it in the rate of the
reverse step itself. That step now carries a saturable activation by
Ins(1,3,4)P3, so the trisphosphate both speeds the removal of the
1-phosphate and takes it. The factor is one when Ins(1,3,4)P3 is
absent, so the default cell is unchanged.

Second addition, here: the Ins(3,4,5,6)P4 of l10_itpk1 restrains the
chloride flux through the ANO2 pores of l08_ano2, in both directions,
since a shut pore passes nothing either way. The channel keeps its
calcium gate, its pore count and its full material accounting; this
only scales the conductance, and with no Ins(3,4,5,6)P4 nothing
changes. So the enzyme's direction now sets a chloride conductance,
which is what distinguishes the changed form: Ins(1,3,4)P3 rises,
the 1-phosphate comes off, Ins(3,4,5,6)P4 accumulates, chloride
movement falls, and the forward 1-kinase of l10_itpk1 spending ATP
is what relieves it again.

Assumed, and the main caveat: the 2002 work was on epithelial
chloride secretion at a time when the calcium-activated chloride
channel had no molecular identity, and later work assigns that
current to ANO1. This cell has ANO2, the olfactory paralogue, and
no ANO1, so only the sign is borrowed across the family, as other
modules here borrow a sign across paralogues. A measured ANO1
sensitivity on an ANO1 stock would replace it. The midpoint is
assumed at 1 U, the cell's usual scale, since the paper reports no
constant, and the restraint is complete at saturation rather than
partial. Protons, volume and voltage are untouched. Illustrative,
not a prediction.
"""
from cellmodel import Component, Flow, Quantity, Stock, T, U, control, parameter, reads_amount, reads_flow
from runs.contributions import l08_ano2 as channel
from runs.contributions.l10_itpk1 import four as ip4


class ChlorideRestraint(Component):
    source = (
        "PMID 11909533: Ins(3,4,5,6)P4 regulates chloride channel "
        "conductance and raising it inhibits epithelial secretion. "
        "The sign only is borrowed, onto the ANO2 pores this cell "
        "has. Assume a hyperbolic restraint with a 1 U midpoint and "
        "complete block at saturation, applied equally to both "
        "directions of flux, since a shut pore passes neither. No "
        "constant is reported."
    )
    restraint: Stock = reads_amount(U)
    conductance: Flow = reads_flow(U / T)
    midpoint = parameter(1 * U, within=(0.001, 1000))
    hold = control(target=conductance,
                   replace=conductance.baseline * midpoint / (midpoint + restraint))


parts: tuple[Component, ...] = tuple(
    ChlorideRestraint(restraint=ip4, conductance=flux).named("l05_ip4_ano2_" + name)
    for name, flux in (("export", channel.route.export), ("entry", channel.route.entry))
)
# No new stock. Ins(3,4,5,6)P4 keeps its owner in l10_itpk1 and is read
# here, not drawn; the chloride pools keep theirs in l06_slc6a14.
start: dict[Stock, Quantity] = {}
