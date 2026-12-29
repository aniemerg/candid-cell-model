"""Conditional E4F1 activation feeds the shared thiamine carrier.

Q66K89 GO:0001228 supports activation. E4F1 promoter occupancy and
expression in mouse fibroblasts (PMC5047171, Fig 1) support Slc25a19
as a direct target, unlike Pdha1. Borrow this dependency for an
optional human E4F1-responsive promoter cohort. Keep tRNA and thiamine
pools independent. Carrier activity also requires counter-substrate
and a thiamine pulse in l06_tpk1.

As in l04_foxm1 assume 0.01 U maximum background Pol II weight,
1/T binding at 1 U active factor and 0.5/T release. The effective
1/T delivery per active message includes translation and insertion.
Only modulate the pre-existing carrier source. The baseline with no
added E4F1 retains its original 0.05 U/T supply.
"""
from cellmodel import Component, Quantity, Stock, U
from runs import accessibility as ac
from runs.contributions import l04_mnt as mnt, l04_pax8 as pax, l04_tead1 as sites
from runs.contributions import l06_tpk1 as transport, transcription as tx, translation as tr
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import Synthesis


class E4fOccupancy(sites.TeadOccupancy):
    source = "Q66K89. One promoter-bound activation unit per occupied locus equivalent."


class Slc25a19Template(mnt.MNTTemplate):
    source = "PMC5047171. Use occupied promoter weight for the inducible transcript."


class Slc25a19Delivery(pax.NisSupply):
    source = "Assume rapid maturation and insertion into the mitochondrial inner membrane."


factor = cell.stock(nucleus, "competent_e4f1", U)
site = cell.stock(nucleus, "slc25a19_promoter", U)
occupied = cell.stock(nucleus, "e4f1_slc25a19", U)
message = cell.stock(cytosol, "slc25a19_mrna", U)
inactive = cell.stock(cytosol, "inactive_slc25a19_mrna", U)
occupancy = E4fOccupancy(factor=factor, site=site, occupied=occupied)
template = Slc25a19Template(
    productive=ac.productive, actb=tx.actb_available, aldh2=tx.aldh2_available,
    available=occupied, message=message,
)
decay = tr.MessageDecay(message=message, inactive=inactive).named("slc25a19_decay")
supply, = (p for p in transport.parts if isinstance(p, Synthesis) and p.protein.key == transport.carrier.key)
delivery = Slc25a19Delivery(message=message, delivery=supply.produce)
parts: tuple[Component, ...] = (occupancy, template, decay, delivery)
start: dict[Stock, Quantity] = {
    factor: 0 * U, site: 0.01 * U, occupied: 0 * U, message: 0 * U, inactive: 0 * U,
}
