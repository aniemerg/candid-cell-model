"""Partition the same two extracellular peptides between GALR2 and GALR3.

O60755, PMIDs 24517231 and 9832121. Represent GALR3 coupling by
the shared Gi2 reporter and leave GNA11 to GALR2. Treat coexpression
as optional. No extrapolation of assay potency to model affinity.
Compare both exchange pathways when GALR3 competes for fixed ligand
amounts. Count each ligand free plus both receptor-bound forms. Sum
the two bound GALR3 states with free GALR3 and follow Gi2 reset.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l01_galr2 import outside as galanin
from runs.contributions.l06_pac1 import PeptideAccess
from runs.contributions.l06_spx import SpexinSignal, outside as spexin
from runs.contributions.l08_gnai2 import active, resting
from runs.contributions.l10_cyclase import gdp, gtp
from runs.contributions.l12_npy2r import Y2Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class GalR3Exchange(SpexinSignal):
    source = (
        "Use matched kinetics to isolate routing at equal effective "
        "potency. Borrow Y2 1 T encounter, residence and exchange at "
        "unit inputs and 2/T allocation for peptide and receptor."
    )


free = cell.stock(cytosol, "surface_galr3", U)
gal = cell.stock(cytosol, "galanin_galr3", U)
spx = cell.stock(cytosol, "spexin_galr3", U)
parts: tuple[Component, ...] = (
    PeptideAccess(available=galanin).named("galanin_access"),
    PeptideAccess(available=spexin).named("spexin_access"),
    Y2Access(receptor=free).named("galr3_access"),
    GalR3Exchange(ligand=galanin, receptor=free, complex_=gal, inactive=resting,
                  switched=active, donor=gtp, displaced=gdp).named("galanin_galr3_exchange"),
    GalR3Exchange(ligand=spexin, receptor=free, complex_=spx, inactive=resting,
                  switched=active, donor=gtp, displaced=gdp).named("spexin_galr3_exchange"),
)
start: dict[Stock, Quantity] = {free: 0 * U, gal: 0 * U, spx: 0 * U}
