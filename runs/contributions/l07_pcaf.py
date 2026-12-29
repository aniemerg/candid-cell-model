"""PCAF-SAGA competes with GCN5-SAGA for both H3K9 and acetyl-CoA.

CPX-6802 Description (ECO:0005547) favors H3. Mouse fibroblast studies
(PMC3025463, GCN5/PCAF double deletion) motivate K9 rather than K27.
That family-level result does not establish a rate for human KAT2B-SAGA.
Assume separately assembled complexes with the same SGF29 access response
and effective activity as the KAT2A route. Leave subunit counts unresolved.

Compare 0.5 U SAGA donor alone to the same amount plus 1 U initial
KAT2B-SAGA. Set supply to 0.05 U/T to maintain that pulse at 1 U.
Reference omits added KAT2B and its supply. Each write consumes one
donor and returns CoA. Track both writer extents and the BRD4 pool.
"""

from cellmodel import Component, Quantity, Stock, T, U
from runs import protein_turnover as pt
from runs.contributions import l07_saga as s
from runs.contributions.l07_kmt2a import me2
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.nuclear_inventory import cell, nucleus


class PcafAcetylation(s.SagaAcetylation):
    source = "CPX-6802 and PMC3025463. Use the KAT2A law for comparison at matched inputs."


pcaf = cell.stock(nucleus, "active_kat2b_saga", U)
start: dict[Stock, Quantity] = {pcaf: 0 * U}
supply = pt.synthesis(pcaf, 0 * U / T, source="Optional additional SAGA assembly.")
loss = pt.degradation(pcaf, 0.05 / T, source="Borrow KAT2A's assumed 20 T lifetime.")
writer = PcafAcetylation(
    enzyme=pcaf, dimethyl=me2, donor=s.acetyl_coa,
    acceptor=s.k9_free, marked=s.k9_ac, coa=s.coa,
)
# Limit each substrate to two pool equivalents per T, with proportional
# allocation when combined demand binds. This is a synthetic access scale.
parts: tuple[Component, ...] = (
    supply, loss, writer,
    # The loss here and the TBX5 complex of l07_tbx5_taz_pcaf both draw
    # the assembled KAT2B-SAGA, so its one policy sits here.
    RemodelerAccess(pool=pcaf).named("active_kat2b_saga_access"),
    RemodelerAccess(pool=s.acetyl_coa).named("saga_donor_access"),
    RemodelerAccess(pool=s.k9_free).named("saga_k9_access"),
)
