"""A conditional smooth-muscle TEAD1 target draws on shared translation.

R03 P28347 GO:0000981. Mouse vascular smooth muscle and human cell
study doi:10.1161/CIRCRESAHA.118.314187 supports positive SLC1A5
regulation through promoter binding. Assume competent cofactors in an
optional TEAD1 pulse and one effective binding unit per promoter unit.
Only the inducible increment is tracked. No active tissue-specific cohort
is present initially. The default is not an estimate of expression.

Borrow l04_mnt's 0.01 U background promoter allocation, 1/T binding at
1 U supplied activator, and a 2 T mean residence. Each completion adds
one reusable cytosolic template after implicit maturation. Follow newly
made SLC1A5 precursor equivalents before trafficking, without inferring
surface abundance or transporter activity.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs import accessibility as ac
from runs.contributions import l04_mnt as mnt, transcription as tx, translation as tr
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus


class TeadOccupancy(Component):
    source = "P28347. Fixed short-interval cohorts of competent TEAD1 and receptive promoter sites."
    factor: Stock = reads_amount(U)
    site: Stock = reads_amount(U)
    occupied: Stock = reads_amount(U)
    association = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    bind = cycle(
        rate=association * factor * site,
        per_cycle=[spend(1, factor), spend(1, site), form(1, occupied)],
    )
    leave = cycle(
        rate=release * occupied,
        per_cycle=[spend(1, occupied), form(1, site), form(1, factor)],
    )


class Slc1a5Template(mnt.MNTTemplate):
    source = "Use the occupied TEAD1 fraction for SLC1A5's inducible transcription weight."


factor = cell.stock(nucleus, "competent_tead1", U)
site = cell.stock(nucleus, "slc1a5_available_promoter", U)
occupied = cell.stock(nucleus, "slc1a5_tead1", U)
message = cell.stock(cytosol, "slc1a5_mrna", U)
inactive = cell.stock(cytosol, "inactive_slc1a5_mrna", U)
engaged = cell.stock(cytosol, "slc1a5_ribosomes", U)
precursor = cell.stock(cytosol, "slc1a5_precursor", U)
occupancy = TeadOccupancy(factor=factor, site=site, occupied=occupied)
template = Slc1a5Template(
    productive=ac.productive, actb=tx.actb_available, aldh2=tx.aldh2_available,
    available=occupied, message=message,
)
translation = tr.Translation(
    message=message, free=tr.free, engaged=engaged, product=precursor,
).named("translate_slc1a5")
decay = tr.MessageDecay(message=message, inactive=inactive).named("slc1a5_decay")
parts: tuple[Component, ...] = (occupancy, template, translation, decay)
start: dict[Stock, Quantity] = {
    factor: 0 * U, site: 0.01 * U, occupied: 0 * U, message: 0 * U,
    inactive: 0 * U, engaged: 0 * U, precursor: 0 * U,
}
