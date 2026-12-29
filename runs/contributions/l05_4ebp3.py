"""O60516, PMID 9593750. Resolve hypophosphorylated 4E-BP3 competing
for the eIF4G interaction surface on cap-associated eIF4E. Borrow
l05_cap's reversible 1:1 occupancy equation and equal-affinity scenario
(2/(U T) association, 0.5/T dissociation). Count this partner separately
from CYFIP1-FMRP. Assume a short pulse with phosphorylation state fixed.
No MAP1B specificity is assigned.

Compare eIF4G3 recruitment and MAP1B starts at fixed eIF4G3 across
different 4E-BP3 supplies. Include occupied in the shared cap balance
and the 4E-BP3 inventory. Only the free repressor retires.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l05_cap import cap, CapPartner
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


free = cell.stock(cytosol, "hypophosphorylated_eif4ebp3", U)
occupied = cell.stock(cytosol, "map1b_eif4e_4ebp3", U)
parts: tuple[Component, ...] = (
    CapPartner(cap=cap, partner=free, occupied=occupied).named("eif4ebp3_binding"),
    Access(pool=free).named("eif4ebp3_access"),
    synthesis(free, 0 * U / T, source="Optional cap-competent repressor supply."),
    degradation(free, 0.05 / T, source="Assume 20 T lifetime, ten cap residence times."),
)
start: dict[Stock, Quantity] = {free: 0 * U, occupied: 0 * U}
