"""R-HSA-451403, PMID 15994232. Resolve two scaffold alternatives
from podocyte nephrin association data. Select an accessible
SPTAN1:SPTBN1 heterodimer before lattice incorporation, or one
mobile MAGI2. The data motivate association without establishing
a direct binding site. Assume local recruitment temporarily removes
the whole scaffold from other locations. PDZ1 accessibility indexes
mobile MAGI2 without assigning nephrin to the ADRB1 binding site.

Vary nephrin clustering and compare spectrin tetramer supply and
IQGAP1 retention. Each occupied site retains one associated KIRREL
set, one dimer equivalent (six pooled motifs) and one scaffold.
Count both spectrin chains when held. No simultaneous binding
or fixed multi-scaffold complex assumed over this pulse.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l01_sptan1 import dimer
from runs.contributions.l05_iqgap1 import SlitIqgap, sites
from runs.contributions.l09_turnover import Access
from runs.contributions.l12_magi2 import free
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class SlitAdaptor(SlitIqgap):
    source = "Borrow IQGAP1 1 T capture at unit input and 1 T residence, with free motif allocation upstream."


spectrin = cell.stock(cytosol, "nphs1_kirrel_sptan1_sptbn1", U)
magi = cell.stock(cytosol, "nphs1_kirrel_magi2", U)
parts: tuple[Component, ...] = (
    SlitAdaptor(scaffold=dimer, motifs=sites, held=spectrin).named("slit_spectrin"),
    SlitAdaptor(scaffold=free, motifs=sites, held=magi).named("slit_magi2"),
    Access(pool=free).named("mobile_magi2_access"),
)
start: dict[Stock, Quantity] = {spectrin: 0 * U, magi: 0 * U}
