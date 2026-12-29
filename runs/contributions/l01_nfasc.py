"""R-HSA-373733. Glial NF155 traps an axonal CNTN1:CASPR contact.

PMID 17093057 supports contactin-dependent CASPR delivery and NF155
recognition of high-mannose contactin in CHO cells. PMID 14676309
found inhibited recognition. Select a compatible surface cohort only,
with absent trans binding as the alternative. Supply preassembled cis
pairs, excluding unescorted CASPR export. Treat site as the axonal
contactin pool and glial NF155 as an apposed finite boundary.

Compare access of L1CAM to released CNTN1 across NF155 supplies.
Count one of each axonal partner in either assembled state, plus an
NF155 in the trans contact. Assume cis exchange is possible only
outside the trans junction. No hepatocyte copy counts transferred.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l01_cntn1 import site
from runs.contributions.l02_nrxn2 import TransContact
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class ParanodalPair(TransContact):
    source = "Borrow l01_l1_f3 unit association 1/(U T) and 2 T residence for both contacts."


caspr, cis, nf155, junction = states = tuple(cell.stock(cytosol, name, U) for name in (
    "axonal_surface_cntnap1", "axonal_cntn1_cntnap1", "apposed_nf155", "cntn1_cntnap1_nf155",
))
parts: tuple[Component, ...] = (
    ParanodalPair(receptor=caspr, sites=site, occupied=cis).named("cntnap1_cis"),
    ParanodalPair(receptor=cis, sites=nf155, occupied=junction).named("nf155_trans"),
    Access(pool=cis).named("cntnap1_cis_access"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
