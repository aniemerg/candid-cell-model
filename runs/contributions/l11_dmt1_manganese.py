"""The endosomal DMT1 carrier also empties Mn(II) into the cytosol.

The annotated step. P49281 GO:0034755 iron ion transmembrane transport,
IDA, with has_start_location GO:0005768 endosome, has_end_location
GO:0005829 cytosol and has_input CHEBI:29033 Fe(II); the same study
supports GO:0005384 manganese ion transmembrane transporter activity.
The iron leg of that pair is already in the cell: l11_steap3 reduces
endosomal ferric pairs with STEAP3 and hands the ferrous pairs through
its endosomal_dmt1 cohort into the cytosolic labile iron of
l09_ferritin, and l01_dmt1 runs the separate surface carrier against
extracellular Fe(II) and vanadyl. The manganese leg from the same
membrane is absent, which is what this adds.

The physiological form, from the cited study. PMID 17293870 (Mackenzie,
Takanaga, Hubert, Rolfs, Hediger, Biochem J 2007;403:59-69) expressed
each of the four human DMT1 isoforms in Xenopus oocytes and measured
transport under voltage clamp and by radiotracer. All four behave as
H(+)-coupled divalent metal-ion transporters, and the isoforms do not
differ materially in their transport properties: apparent affinity for
Fe(II) is in the low micromolar range at acidic pH and Mn(II) is carried
with a comparable apparent affinity by the same carrier. Isoform 1,
which the localization lead names, is the early-endosome form. So the
same carrier that releases transferrin-cycle iron releases manganese,
in the same direction, down the endosomal proton gradient.

What changes over time, and what sees it. Endosomal Mn(II) falls and
cytosolic manganese rises. That cytosolic pool is not a sink here: it is
the one l09_tmem165 owns and spends to load Golgi manganese, which is
what the Golgi glycosyltransferases of this cell read, and the same pool
ACACA holds (l08_acaca_manganese) and the secretory-pathway pumps draw
on. So an endosomal manganese load now reaches Golgi glycosylation
through an existing route rather than stopping at the membrane.

Competing demands on one carrier. The carrier is l11_steap3's
endosomal_dmt1 cohort, read and retained, never spent and never
resupplied here: that module owns its delivery and loss. Because
Fe(II) and Mn(II) occupy the same binding site with comparable apparent
affinity, endosomal ferrous iron is read as a competitive load on the
manganese rate. The reciprocal term is deliberately one-sided, the
convention l10_arsa_sm3 states for the two ARSA sulfatides: the iron
leg in l11_steap3 is left unchanged, so with both metals present this
branch yields to iron and the iron flux does not yet slow. Adding the
matching manganese term to l11_steap3's rate is the one edit that would
close it, and belongs to that module's owner.

Accounting. l11_steap3 counts endosomal iron in pairs of two Fe, so its
ferrous amount is doubled where it enters the competition as an ion
count. Manganese is counted as single ions, matching the cytosolic
manganese pool of l09_tmem165. The co-transported protons are buffered,
as elsewhere in this cell, and no separate acidification cost is
charged: the V-ATPase that maintains the gradient is not modeled, which
is what the fixed effective turnover absorbs along with carrier
recycling and the fraction of the cohort facing the lumen.

Measured, borrowed and assumed. Measured (PMID 17293870): that DMT1
carries both Fe(II) and Mn(II) as an H(+)-coupled symporter, that the
isoforms share transport properties, and that the apparent affinities
for the two metals are comparable in the low micromolar range. No
turnover number for the endosomal carrier in a human cell is reported
there. Borrowed: the 1/T maximal turnover and the 1 U half-response are
l11_steap3's own scale for the iron leg of the same carrier, reused
unchanged so the two metals are on one footing. Assumed: the unit
competition weight, which is the simplest reading of comparable
affinities and is the first number to replace from a side-by-side K0.5;
and that transport is effectively one-way over the interval, since the
cytosolic pool is drawn down by TMEM165 and the lumen is acidic.
A zero starting amount for endosomal manganese means an unsupplied
lumen, not an unknown amount; supplying it is the illustrative pulse.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l09_tmem165 import mn as cytosolic_manganese
from runs.contributions.l11_steap3 import ferrous, transporter
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class EndosomalManganeseRelease(Component):
    """One carrier, two metals; the carrier is read and retained."""

    source = (
        "PMID 17293870, human DMT1 isoforms in Xenopus oocytes: the same "
        "H(+)-coupled carrier moves Fe(II) and Mn(II) with comparable "
        "apparent affinity, and isoform 1 is the early-endosome form. "
        "Borrow l11_steap3's 1/T turnover and 1 U half-response for the "
        "iron leg of this carrier. Assume a unit competition weight for "
        "iron, counted as two ions per ferrous pair, and buffered "
        "co-transported protons. The effective turnover absorbs carrier "
        "recycling, the luminal-facing fraction and the V-ATPase that "
        "holds the gradient."
    )
    carrier: Stock = reads_amount(U)
    lumen: Stock = reads_amount(U)
    cytosolic: Stock = reads_amount(U)
    ferrous: Stock = reads_amount(U)
    turnover = parameter(1 / T, nonnegative=True)
    half = parameter(1 * U, within=(0.001, 1000))
    weight = parameter(1.0, nonnegative=True)
    release = cycle(
        rate=turnover * carrier * lumen / (half + lumen + weight * 2 * ferrous),
        per_cycle=[move(1, lumen, cytosolic)],
        publish_extent=True,
    )


# Endosome-facing, indexed as in l11_steap3, which keeps such stocks in
# the cytosolic inventory. The carrier and its iron substrate belong to
# that module; only the luminal manganese is declared here.
lumen = cell.stock(cytosol, "endosomal_manganese", U)
parts: tuple[Component, ...] = (
    EndosomalManganeseRelease(carrier=transporter, lumen=lumen,
                              cytosolic=cytosolic_manganese,
                              ferrous=ferrous).named("l11_dmt1_manganese_release"),
)
# Illustrative: supply endosomal manganese with and without an endosomal
# ferric pulse through STEAP3, and compare Golgi manganese loading and
# ACACA occupancy against the labile iron the same carrier delivers.
# Count each manganese once across the lumen, the cytosolic pool and the
# Golgi store. No enzyme supply or loss here: l11_steap3 owns the
# endosomal DMT1 cohort, and l09_tmem165 owns cytosolic manganese.
start: dict[Stock, Quantity] = {lumen: 0 * U}
