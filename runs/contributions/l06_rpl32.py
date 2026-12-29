"""LARP1 competition between small and large subunit TOP transcripts.

PMC4481205 mammalian RPL32 5' leader reporter supports repression.
Borrow l05_rps16 stable transcript, LARP1 kinetics, translation and
import. One occupied cap withholds a LARP1 from RPS16 and excludes
new starts. No direct coupling to mTOR inferred.

P62910, PMID 23636399 structural eL32. Reassign a subset of nuclear
eL31/uL15 particles awaiting eL28 to the eL32-deficient state. Resolve
one structural eL32 addition before eL28 only for that subset. Count
eL32 incorporation by load extent through the GTPBP4 route.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount, spend
from runs.contributions import l05_rps16 as top, translation as tr
from runs.contributions.l06_gtpbp4 import incomplete
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation


class El32Loading(Component):
    source = "Borrow eL28 loading of 2/(U T). Relative order is illustrative."
    protein: Stock = reads_amount(U)
    missing: Stock = reads_amount(U)
    ready: Stock = reads_amount(U)
    capture = parameter(2 / (U * T), nonnegative=True)
    load = cycle(rate=capture * protein * missing,
                 per_cycle=[move(1, missing, ready), spend(1, protein)], publish_extent=True)


message, occupied, engaged, new = (cell.stock(cytosol, name, U) for name in (
    "rpl32_top_mrna", "larp1_rpl32_top", "rpl32_ribosomes", "new_rpl32",
))
arrived = cell.stock(nucleus, "nucleolar_rpl32", U)
missing = cell.stock(nucleus, "joint_pre60s_waiting_for_rpl32_rpl28", U)
parts: tuple[Component, ...] = (
    top.CapPartner(cap=message, partner=top.larp1, occupied=occupied).named("larp1_rpl32"),
    tr.Translation(message=message, free=tr.free, engaged=engaged, product=new).named("translate_rpl32"),
    top.Es1Import(new=new, arrived=arrived).named("import_rpl32"),
    Access(pool=new).named("rpl32_access"),
    degradation(new, 0.2 / T, source="Borrow RPS16 loss without mapping total hepatocyte hours."),
    El32Loading(protein=arrived, missing=missing, ready=incomplete),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (message, occupied, engaged, new, arrived, missing)}
