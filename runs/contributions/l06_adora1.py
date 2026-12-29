"""P30542. At matched surface ADORA1 and Gi2 vary extracellular
adenosine, or the ENT1, ADA2 and ecto-ADA routes that set it, and
compare active receptor and Gi2-GTP. l08_gnai2 supplied the active
receptor only as a ready-made pulse. Here adenosine itself makes it:
one adenosine per receptor, taken from the shared extracellular
adenosine stock and given back on release. So a cell that clears
adenosine faster now sees less Gi2 exchange. The occupied receptor
is the existing active ADORA1 stock, whose loss in l08_gnai2 takes
its adenosine with it.
Implemented and parse-checked only. Not exercised in a run.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l02_nrxn2 import TransContact
from runs.contributions.l08_gnai2 import receptor as occupied
from runs.contributions.l09_ada2 import adenosine
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class AdenosineOccupancy(TransContact):
    source = (
        "PMID 29925945 (Draper-Joyce 2018, cryo-EM of the human "
        "receptor) one adenosine in the A1 receptor engaged with a "
        "Gi2 heterotrimer, the measured stoichiometry and partner "
        "used here. No rate is taken from it. Assumed: every "
        "occupied receptor is active, 1/(U T) capture and 2 T "
        "residence from the borrowed contact class. The U scale of "
        "extracellular adenosine is not calibrated to the receptor "
        "affinity, so occupancy here is illustrative."
    )


# Owned here: the unoccupied surface receptor. Adenosine and the active
# receptor keep their owners and policies (external_adenosine_access in
# l08_ent1, active_adora1_access in l08_gnai2).
surface = cell.stock(cytosol, "surface_adora1", U)
parts: tuple[Component, ...] = (
    AdenosineOccupancy(receptor=surface, sites=adenosine, occupied=occupied).named("l06_adora1_adenosine_occupancy"),
    Access(pool=surface).named("l06_adora1_surface_access"),
    synthesis(surface, 0 * U / T, source="Optional ADORA1 surface supply. No Translation makes it yet."),
    degradation(surface, 0.1 / T, source="Borrow the active ADORA1 10 T lifetime of l08_gnai2."),
)
start: dict[Stock, Quantity] = {surface: 0 * U}
