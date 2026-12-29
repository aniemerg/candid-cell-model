"""R-HSA-1497883, ferrous iron reduces the BH3 radical back to BH4.
This is the third fate of the radical that l06_bh4_ascorbate owns,
beside the ascorbate rescue and the disproportionation, and the one
that costs the cell iron instead of ascorbate.

What limits the step: the radical, made on the eNOS cycle
(l06_enos_bh3) or by superoxide, and the labile iron pool of
l09_ferritin, which ferritinophagy fills and which ferroxidase export
(l05_cp), the endosomal reduction route (l11_steap3) and heme turnover
(l11_hmox2) also move. How that changes the next use of the product:
rescued BH4 goes back to NOS3 pterin capture and AGMO, as with the
ascorbate route, but here the price is labile Fe(II), so a cell short
of ascorbate keeps its cofactor by spending iron, and the same iron is
no longer available for the loading routes that draw on that pool.

Stoichiometry: one electron per radical, so two radicals per labile
cage-load equivalent, which l01_iron counts as two Fe. This cell keeps
no cytosolic ferric stock, so the oxidized iron simply leaves the
labile pool, as l05_cp also treats it. Replace that when a ferric pool
exists. Protons buffered.
Implemented and parse-checked only. Not exercised in a run.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l05_spr import bh4
from runs.contributions.l06_bh4_ascorbate import radical
from runs.contributions.l09_ferritin import iron


class IronRescue(Component):
    source = (
        "PMID 15476407, the event's reference, as recalled and not "
        "re-read here: a one-electron reductant returns the BH3 "
        "radical to BH4, with ferrous iron among those considered. No "
        "rate is taken from it. Assumed: 1/(U T) at unit radical and "
        "unit labile load, a tenth of the ascorbate rescue in "
        "l06_bh4_ascorbate, since ascorbate is the reductant those "
        "experiments favour; two radicals reduced per cage-load "
        "equivalent; and no ferric product, as this cell has no "
        "cytosolic ferric stock. All three are replaceable."
    )
    radical: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    cofactor: Stock = reads_amount(U)
    rescue = parameter(1 / (U * T), nonnegative=True)
    reduce_back = cycle(rate=rescue * radical * donor,
                        per_cycle=[spend(2, radical), spend(1, donor), form(2, cofactor)],
                        publish_extent=True)


# No new stock. The radical keeps l06_bh4_ascorbate with its policy
# there, BH4 keeps l05_spr, and the labile iron pool keeps l09_ferritin,
# where its policy is added with this change.
parts: tuple[Component, ...] = (
    IronRescue(radical=radical, donor=iron, cofactor=bh4).named("l06_bh4_iron_rescue"),
)
start: dict[Stock, Quantity] = {}
