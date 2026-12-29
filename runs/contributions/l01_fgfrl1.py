"""Surface and shed FGFRL1 share FGF2 without a kinase step.

Q8N441. PMID 19920134 reports ectodomain shedding in HEK293 cells
and FGF2 recognition by both forms. The 4.16 nM affinity measured
for FGF3 does not calibrate FGF2 capture. Supply separately measured
or assumed surface and already shed pools at the start of a short
interval before further cleavage. Assume permissive local glycans.

At fixed total ligand vary receptor ectodomain availability and
compare FGFR2c activation and perlecan retention. Count one FGF2
in either complex. A soluble ectodomain represents no membrane
tail or catalytic activity. No receptor phosphorylation assigned.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l02_nrxn2 import TransContact
from runs.contributions.l05_hpse import fgf2
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class LigandBuffer(TransContact):
    source = (
        "Assume one effective ligand site, association 1/(U T), "
        "2 T local residence and negligible loss of shed sites."
    )


surface, soluble, bound, carried = (cell.stock(cytosol, label, U) for label in (
    "surface_fgfrl1", "shed_fgfrl1", "surface_fgfrl1_fgf2", "shed_fgfrl1_fgf2",
))
parts: tuple[Component, ...] = (
    LigandBuffer(receptor=surface, sites=fgf2, occupied=bound).named("membrane_fgfrl1"),
    LigandBuffer(receptor=soluble, sites=fgf2, occupied=carried).named("soluble_fgfrl1"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (surface, soluble, bound, carried)}
