"""Q9Y4F1. PMID 23209303 supports postsynaptic Farp1 FERM
association with SynCAM1 and Rac1 activation after clustering in
neurons. Restrict to accessible, already clustered CADM1 tails.
Assume spine exchange contributes to the common RAC1-GTP cohort.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l02_igsf5 import JunctionalMagi
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_cyclase import gtp, gdp
from runs.contributions.l11_armus import rac
from runs.contributions.l12_kalrn import inactive
from runs.contributions.l12_plekhg3 import EdgeExchange
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class PostsynapticCapture(JunctionalMagi):
    source = (
        "Assume 1:1 reversible FARP1 capture per competent SynCAM1 "
        "tail, 1 T at unit input and 2 T residence. Only bound FARP1 "
        "drives exchange. Use the same 1/T unit-input exchange as "
        "Kalirin and retain GEF through catalysis."
    )


mobile = cell.stock(cytosol, "postsynaptic_farp1", U)
tails = cell.stock(cytosol, "clustered_cadm1_tails", U)
local = cell.stock(cytosol, "cadm1_farp1", U)
parts: tuple[Component, ...] = (
    PostsynapticCapture(ligand=tails, free=mobile, occupied=local),
    EdgeExchange(local=local, resting=inactive, active=rac, donor=gtp, released=gdp).named("farp1_rac1"),
    Access(pool=mobile).named("farp1_access"),
    synthesis(mobile, 0 * U / T, source="Optional neuronal pulse."),
    degradation(mobile, 0.1 / T, source="Borrow Kalirin free loss, protect bound GEF."),
)
# At matched RAC1-GDP compare ARMUS recruitment with different tail
# pulses. Tails + local is fixed. Count GTP-bound RAC1 in guanine totals.
start: dict[Stock, Quantity] = {mobile: 0 * U, tails: 0 * U, local: 0 * U}
