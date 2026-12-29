"""Bridge a matrix fibrillin site to tropoelastin via fibulin-2.

PMID 17255108 supports ternary complex formation through the first
hybrid region without inhibiting FBN1 self-assembly. Model capture
after incorporation. Assume an overlapping effective N-terminal
footprint with MFAP2, separate from integrin contacts, in permissive
extracellular calcium. One dimer counts as one bridging opportunity.

At matched mature FBN1 and precursor patches vary FBLN2 and compare
MFAP2 engagement and LTBP4 deposition. Count one amino site and one
FBLN2 dimer in both complexes and one precursor in the ternary.
No assignment of the ternary to an irreversible crosslinking route.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l05_mfap2 import FibrillinBridge, amino, cargo
from runs.contributions.l09_turnover import Access
from runs.contributions.l12_fbln2 import dimer
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class FibulinAdaptor(FibrillinBridge):
    source = (
        "Borrow MFAP2 sequential reversible capture and escape "
        "scales. Assume FBN1 binds before tropoelastin."
    )


pair = cell.stock(cytosol, "fbn1_fbln2_dimer", U)
held = cell.stock(cytosol, "fbn1_fbln2_dimer_tropoelastin", U)
parts: tuple[Component, ...] = (
    FibulinAdaptor(free=dimer, pair=pair, held=held, amino=amino, cargo=cargo),
    Access(pool=amino).named("fbn1_amino_access"),
    Access(pool=pair).named("fbn1_fbln2_access"),
)
start: dict[Stock, Quantity] = {pair: 0 * U, held: 0 * U}
