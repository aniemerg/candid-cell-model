"""Q8WTV1. PMID 20200153 identifies HCF-1 as a THAP3 partner.
The RRM1 promoter recruitment experiment implicates THAP1, so
do not attribute RRM1 activation to THAP3. Count the HCF-binding
step only, independent of subsequent OGT recruitment.

Assume one THAP3 masks one processed HCF-1 from simultaneous PRC
engagement. Compare TFB1M message at matched GABP, NRF1, PRC and
limiting HCF-1 with varying nuclear THAP3. Competition is a hypothesis.
Count complex in both inventories, with free HCF loss still in l03.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l03_hcfc1 import hcf
from runs.contributions.l05_cap import CapPartner
from runs.nuclear_inventory import cell, nucleus


class ThapContact(CapPartner):
    source = "Borrow cap-partner binding 2/(U T) and release 0.5/T for a reversible nuclear contact."


free = cell.stock(nucleus, "available_thap3", U)
bound = cell.stock(nucleus, "thap3_hcfc1", U)
parts: tuple[Component, ...] = (ThapContact(cap=hcf, partner=free, occupied=bound),)
start: dict[Stock, Quantity] = {free: 0 * U, bound: 0 * U}
