"""One supply of free cap and RNA-body enzymes for all cytosolic clients.

Keep these handles independent of protein delivery. DCP2, XRN1 and
other proteins used by the decay machinery can themselves be supplied
by translating transcripts with explicit lifetimes. The existing
l04_dcp2 contribution owns their starting amounts and turnover.
"""

from cellmodel import U
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


dcp2 = cell.stock(cytosol, "active_dcp2", U)
xrn1 = cell.stock(cytosol, "active_xrn1", U)
cap = cell.stock(cytosol, "m7gdp", U)
