"""CPX-8342, CPX-8306. PMID 7489725 supports heteromerization.
Assume one of each named protein per pair and exchange only off
RNA. Resolve the original l04_fxr closed cohort into exchangeable
partners. Keep muscle isoforms separate. Supply neuronal FXR2 and
compare DLG4 assisted translation and MAP1B cap licensing at equal
total FMRP. Count FXR1 in the MAP1B-bound, both paired and free
states. Count one FXR2 in the mixed pair or DLG4-bound complex.
No assignment of a specific transcript to the mixed pair.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions import l04_fxr as granule, l05_fxr2 as synapse, l06_cyfip1 as switch
from runs.contributions.l05_cap import CapPartner
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


free = cell.stock(cytosol, "neuronal_free_fxr1", U)
mixed = cell.stock(cytosol, "neuronal_fxr1_fxr2", U)
parts: tuple[Component, ...] = (
    Access(pool=free).named("neuronal_fxr1_access"),
    Access(pool=synapse.fxr2).named("neuronal_fxr2_access"),
    Access(pool=granule.available).named("fxr1_fmrp_access"),
    # Match FMRP pair encounter coefficient for distinguishable
    # partners. Assume slower release (10 T) than RNA exchange (2 T).
    CapPartner(cap=free, partner=switch.released, occupied=granule.available,
               dissociation=0.1 / T).named("fxr1_fmrp_pair"),
    CapPartner(cap=free, partner=synapse.fxr2, occupied=mixed,
               dissociation=0.1 / T).named("fxr1_fxr2_pair"),
)
start: dict[Stock, Quantity] = {free: 0 * U, mixed: 0 * U}
