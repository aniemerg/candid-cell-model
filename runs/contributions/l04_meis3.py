"""MEIS3-dependent PDPK1 output in an optional endocrine context.

Q99687 GO:0001228 is by ancestry. Mouse pancreatic cell work
(PMC2996664) supports a direct positive Meis3 effect at Pdpk1.
Borrow that direction as an explicit hypothesis for the human promoter,
assuming the relevant cofactors available only with the optional pulse.
Track the translated 3-phosphoinositide-dependent kinase precursor.
Do not infer mature kinase activity or cellular survival.

Use the same promoter allocation and association constants as the TEAD1
teaching pulse so promoter occupancy is comparable across reporters.
The bound promoter weight reaches at most 0.01 U of the other-gene
allocation. Every translated precursor uses a shared ribosome.
"""
from cellmodel import Component, Quantity, Stock, U
from runs import accessibility as ac
from runs.contributions import l04_mnt as mnt, l04_tead1 as sites, transcription as tx, translation as tr
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus


class MeisOccupancy(sites.TeadOccupancy):
    source = "Q99687. One effective competent MEIS3 unit per occupied promoter."


class Pdpk1Template(mnt.MNTTemplate):
    source = "PMC2996664. Use positive occupancy dependence for the inducible PDPK1 share."


factor = cell.stock(nucleus, "competent_meis3", U)
site = cell.stock(nucleus, "pdpk1_promoter", U)
occupied = cell.stock(nucleus, "meis3_pdpk1", U)
message = cell.stock(cytosol, "pdpk1_mrna", U)
inactive = cell.stock(cytosol, "inactive_pdpk1_mrna", U)
engaged = cell.stock(cytosol, "pdpk1_ribosomes", U)
precursor = cell.stock(cytosol, "new_pdpk1", U)
occupancy = MeisOccupancy(factor=factor, site=site, occupied=occupied)
template = Pdpk1Template(
    productive=ac.productive, actb=tx.actb_available, aldh2=tx.aldh2_available,
    available=occupied, message=message,
)
decay = tr.MessageDecay(message=message, inactive=inactive).named("pdpk1_decay")
translation = tr.Translation(
    message=message, free=tr.free, engaged=engaged, product=precursor,
).named("translate_pdpk1")
parts: tuple[Component, ...] = (occupancy, template, decay, translation)
start: dict[Stock, Quantity] = {
    factor: 0 * U, site: 0.01 * U, occupied: 0 * U, message: 0 * U, inactive: 0 * U,
    engaged: 0 * U, precursor: 0 * U,
}
