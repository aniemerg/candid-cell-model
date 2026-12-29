"""MAR04393. PMID 19352492 mouse peroxisome pore size supports
testing passage of small solutes. Specific human permeability to
charged DHAP remains uncertain. Use the same equal-volume, zero
potential approximation as for acetoacetate, with no background
leak. Omit direct exchange of the larger acylated product.

With GNPAT and donor supplied compare cytosolic TPI1 flux and
peroxisomal acyl-DHAP formation during aldolase input. Track one
C3 phosphate moved into matrix per net entry and one trapped per
ester formed. No new pore cohort.
"""
from cellmodel import Component, Quantity, Stock
from runs.contributions.l05_gnpat import dhap as local
from runs.contributions.l08_pxmp2 import pore
from runs.contributions.l08_pxmp2_ketone import KetonePore
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_fbp2 import dhap


route = KetonePore(channel=pore, local=local, cyt=dhap).named("pxmp2_dhap")
parts: tuple[Component, ...] = (route, Access(pool=local).named("peroxisomal_dhap_access"))
start: dict[Stock, Quantity] = {}
