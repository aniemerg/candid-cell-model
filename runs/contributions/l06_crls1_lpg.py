"""R-HSA-1482689, 1-acyl LPG is acylated back to PG by CRLS1 at the
inner membrane. Tafazzin makes that lysolipid in this cell: l03_tafazzin
moves an acyl chain from PG 34:1 onto LPA, leaving inner-membrane LPG
16:0, and nothing took it further, so it accumulated while the PG it
came from was consumed. This closes that loop.

Enzyme and molecular form: active CRLS1 of l01_serac1, the cardiolipin
synthase, acting here in its reported acyltransferase capacity on
1-acyl LPG with oleoyl-CoA as donor, which rebuilds PG 34:1 from the
16:0 lysolipid. What distinguishes the changed form downstream: LPG has
one chain and is a dead end in this cell, while PG 34:1 is what CRLS1
condenses with CDP-DAG into cardiolipin (l01_serac1) and what tafazzin
takes its donor chain from (l03_tafazzin), so returning the lysolipid
to PG keeps both of those going instead of draining the pool.

The donor is the shared cytosolic oleoyl-CoA of l06_scd5, with its
allocation in l01_lpeat2, so this acylation competes with the
plasmalogen and glycerolipid routes for it, and each transfer releases
one free CoA to l01_naa80. One glycerophosphoglycerol backbone passes
from LPG to PG, so no new stock is needed.
Implemented and parse-checked only. Not exercised in a run.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l01_naa80 import coa
from runs.contributions.l01_serac1 import crls1, pg34
from runs.contributions.l03_gpat3 import OleoylLPAAcylation
from runs.contributions.l03_tafazzin import lpg
from runs.contributions.l06_scd5 import oleoyl


class LysoPgAcylation(OleoylLPAAcylation):
    source = (
        "R-HSA-1482689 with CRLS1 as catalyst and PMID 20025994 as its "
        "reference, as recalled and not re-read here: human CRLS1 "
        "carries an acyltransferase activity on lysophosphatidylglycerol "
        "beside its cardiolipin synthase reaction. No rate is reported. "
        "Borrowed: the dilute 1/(U U T) acyl transfer of the GPAT and "
        "AGPAT steps of this cell, the same coefficient l06_agpat5 "
        "uses, and oleoyl-CoA as donor so the product matches the PG "
        "34:1 that tafazzin consumed. Assumed: one donor and one "
        "acceptor per transfer with the enzyme retained, no preference "
        "between this reaction and cardiolipin synthesis on the same "
        "enzyme, and the 16:0 lysolipid of l03_tafazzin as the whole "
        "acceptor pool. Protons buffered."
    )


# No new stock. The lysolipid keeps its owner (l03_tafazzin), PG 34:1 and
# CRLS1 keep l01_serac1, oleoyl-CoA keeps l06_scd5 with its allocation in
# l01_lpeat2, and free CoA keeps l01_naa80.
parts: tuple[Component, ...] = (
    LysoPgAcylation(active=crls1, donor=oleoyl, acceptor=lpg, product=pg34,
                    released=coa).named("l06_crls1_lpg_acylation"),
)
start: dict[Stock, Quantity] = {}
