"""PMID 23571214. Mouse head ChIP and CBF1 recruitment experiments
support BEND6 at Notch targets. Transfer HES1 repression to a
conditional human neural context. Select pre-existing active BEND6
units without assuming a molecular oligomer count. Assume competition
for the effective HES1 footprint with MAML2 and HES1 feedback,
without displacement of an already associated complex.

Compare finite nuclear BEND6 pulses at fixed RBPJ and NICD1.
Follow MAML2 occupancy and HES1 dimer feedback via l07_maml2.
Count one HES1 site and one RBPJ per engaged BEND6. Protect both
over this short interval and keep existing HES1 promoter weight.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l04_hes5 import empty
from runs.contributions.l07_ptov1 import RepressiveCapture, rbpj
from runs.nuclear_inventory import cell, nucleus


class Bend6Capture(RepressiveCapture):
    source = "Borrow PTOV1 joint 1/(U² T) capture and 2 T residence at the same site."


free = cell.stock(nucleus, "neural_bend6", U)
bound = cell.stock(nucleus, "hes1_rbpj_bend6", U)
parts: tuple[Component, ...] = (
    Bend6Capture(factor=free, partner=rbpj, available=empty, occupied=bound),
)
start: dict[Stock, Quantity] = {free: 0 * U, bound: 0 * U}
