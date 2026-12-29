"""Cooperative human GLUT4 promoter occupancy feeds nascent SLC2A4.

Q9NR83 IDA 707541 and PMID 14630949, human promoter studies, motivate
requiring GLUT4 enhancer factor and MEF2A for the cooperative increment.
Assume one effective unit of each per occupied locus, with independent
activity outside this increment untracked. Compare 1 U SLC2A4RG with
and without 1 U MEF2A, following occupied weight and shared ribosomes.

Reserve 0.01 U of the existing background Pol II weight for this
adipocyte-like scenario. Borrow the TEAD1 maturation and translation
assumptions. Count newly synthesized protein separately from the
labeled vesicle-load cohort in l08_trarg1. Packing stoichiometry and
transport delay are unresolved. No conversion to surface activity.
"""

from cellmodel import Component, Quantity, Stock, T, U
from runs import accessibility as ac, protein_turnover as pt
from runs.contributions import transcription as tx, translation as tr
from runs.contributions.l04_mnt import MNTTemplate
from runs.contributions.l07_zgpat import ZipCapture
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus


class CooperativeCapture(ZipCapture):
    source = (
        "PMID 14630949. Use simultaneous occupancy of two adjacent sites "
        "with conserved factors, assumed 1 T unit-input capture and 2 T residence."
    )


class Slc2a4Output(MNTTemplate):
    source = "PMID 14630949. Treat the jointly occupied weight as productive."


gef = cell.stock(nucleus, "free_slc2a4rg", U)
mef2a = cell.stock(nucleus, "free_mef2a", U)
site = cell.stock(nucleus, "available_slc2a4_promoter", U)
occupied = cell.stock(nucleus, "coactivated_slc2a4_promoter", U)
message = cell.stock(cytosol, "slc2a4_mrna", U)
inactive = cell.stock(cytosol, "inactive_slc2a4_mrna", U)
engaged = cell.stock(cytosol, "slc2a4_ribosomes", U)
precursor = cell.stock(cytosol, "nascent_slc2a4", U)
start: dict[Stock, Quantity] = {
    gef: 0 * U, mef2a: 1 * U, site: 0.01 * U, occupied: 0 * U,
    message: 0 * U, inactive: 0 * U, engaged: 0 * U, precursor: 0 * U,
}
binding = CooperativeCapture(factor=gef, partner=mef2a, available=site, occupied=occupied)
template = Slc2a4Output(
    productive=ac.productive, actb=tx.actb_available, aldh2=tx.aldh2_available,
    available=occupied, message=message,
)
translation = tr.Translation(
    message=message, free=tr.free, engaged=engaged, product=precursor,
).named("translate_slc2a4")
parts: tuple[Component, ...] = (
    binding, template, translation,
    tr.MessageDecay(message=message, inactive=inactive).named("slc2a4_decay"),
    pt.degradation(precursor, 0.1 / T, source="Assume 10 T mean unassembled lifetime."),
    # One policy for free SLC2A4RG. l12_mef2a_mef2d also draws on it.
    Access(pool=gef).named("free_slc2a4rg_access"),
)
