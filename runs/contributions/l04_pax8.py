"""Supply intracellular NIS conditionally through a PAX8-responsive enhancer.

R03 Q06710 GO:0000978 IDA 374712. Human sodium/iodide symporter
enhancer studies (PMID 12351692) support PAX8-dependent activation
in the presence of cooperating factors. Use an optional nuclear PAX8
pulse, interpreted only in a thyroid-competent background with the
cofactors available. No constitutive tissue-specific activation.

Borrow the TEAD1 reporter exchange rates and its 0.01 U maximal share
of background Pol II weight. Fold RNA maturation into template arrival.
Reuse the existing sole NIS source, adding an RNA-dependent term that
pools translation and delivery into its internal inventory. Assume one
new transporter equivalent per active message per T at low abundance.
Surface recruitment and finite external iodide remain in l11_nis.
"""
from cellmodel import Component, Flow, Quantity, Stock, T, U, control, parameter, reads_amount, reads_flow
from runs import accessibility as ac
from runs.contributions import l04_mnt as mnt, l04_tead1 as sites, l11_nis as nis
from runs.contributions import transcription as tx, translation as tr
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus


class PaxOccupancy(sites.TeadOccupancy):
    source = "Q06710. Assume one competent PAX8 unit per responsive enhancer."


class NisTemplate(mnt.MNTTemplate):
    source = "PMID 12351692. Occupied enhancers contribute to the Pol II completion weight."


class NisSupply(Component):
    source = "Assume a linear contribution from the small inducible NIS RNA cohort."
    message: Stock = reads_amount(U)
    delivery: Flow = reads_flow(U / T)
    output = parameter(1 / T, nonnegative=True)
    express = control(target=delivery, replace=delivery.baseline + output * message)


pax8 = cell.stock(nucleus, "competent_pax8", U)
site = cell.stock(nucleus, "nis_enhancer", U)
occupied = cell.stock(nucleus, "pax8_nis_enhancer", U)
message = cell.stock(cytosol, "slc5a5_mrna", U)
inactive = cell.stock(cytosol, "inactive_slc5a5_mrna", U)
occupancy = PaxOccupancy(factor=pax8, site=site, occupied=occupied)
template = NisTemplate(
    productive=ac.productive, actb=tx.actb_available, aldh2=tx.aldh2_available,
    available=occupied, message=message,
)
decay = tr.MessageDecay(message=message, inactive=inactive).named("slc5a5_decay")
delivery = NisSupply(message=message, delivery=nis.supply.produce)
parts: tuple[Component, ...] = (occupancy, template, decay, delivery)
start: dict[Stock, Quantity] = {
    pax8: 0 * U, site: 0.01 * U, occupied: 0 * U, message: 0 * U, inactive: 0 * U,
}
