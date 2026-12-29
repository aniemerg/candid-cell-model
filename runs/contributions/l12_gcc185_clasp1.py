"""UPB-Q7Z460-Q8IWJ2. GCC185 also holds CLASP1 at the trans-Golgi.

PMID 17543864 (Efimov et al. 2007, Dev Cell 12:917; human RPE1
cells). GCC185 recruits CLASPs to the trans-Golgi network, where
they support noncentrosomal microtubules. l01_gcc185_clasp2 selected
CLASP2. Add the paralog on the same GCC185 sites with the same
classes and rates, since the record does not separate the two.

Retention at GCC185 takes CLASP1 from the plus-tip protection of
l01_clasp1 and the kinetochore route of l12_clasp1_cenpe. It also
takes GCC185 sites from CLASP2 and from Rab9 carrier tethering in
l11_rhobtb3, and holds Golgi-proximal minus ends that CAMSAP2 would
otherwise take. Compare tip protection and CLASP2 at the TGN as
CLASP1 varies at matched GCC185 and ends. No new nucleation, gamma
ring activity or dimer incorporation, as in the CLASP2 route.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l01_clasp1 import free
from runs.contributions.l01_gcc185_clasp2 import (
    TransGolgiClasp, TransGolgiRetention, end, gcc185, polymer,
)
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class TransGolgiClaspOne(TransGolgiClasp):
    source = (
        "PMID 17543864, qualitative. Equal GCC185 affinity for CLASP1 "
        "and CLASP2 is assumed: 1/(U T) association and 0.5/T "
        "dissociation, one site per CLASP1. Paralog preference at the "
        "TGN is unknown here, not zero."
    )


class TransGolgiRetentionOne(TransGolgiRetention):
    source = (
        "Borrow the CLASP2 route: 1 T encounter at unit inputs and "
        "4 T patch residence on previously formed ends."
    )


pair = cell.stock(cytosol, "tgn_gcc185_clasp1", U)
held = cell.stock(cytosol, "tgn_gcc185_clasp1_minus_end", U)
parts: tuple[Component, ...] = (
    TransGolgiClaspOne(first=gcc185, second=free, pair=pair).named("l12_gcc185_clasp1_capture"),
    Access(pool=pair).named("l12_gcc185_clasp1_access"),
    TransGolgiRetentionOne(anchor=pair, vacancy=end, lattice=polymer,
                           held=held).named("l12_gcc185_clasp1_retention"),
)
# Each complex counts one GCC185 site and one CLASP1. Held also counts one
# existing end and one terminal lattice dimer. Measured hepatocyte values
# (PMID 35579278: GCC2 3.91e4 copies per cell. PMID 29449567: CLASP1 32.1
# and 36.2 h, GCC2 28.8 and 27.7 h) are whole-cell and interphase. They
# have no mapping to U or T here and set no amount or rate.
start: dict[Stock, Quantity] = {pair: 0 * U, held: 0 * U}
