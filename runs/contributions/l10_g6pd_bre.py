"""R-HSA-9761812. Choose CREBBP from the coactivator set.
At fixed acetylated NFE2L2 and limiting MAFG compare NQO1 induction
and G6PD-dependent NADPH supply with and without an accessible G6PD
element. Count one NFE2L2 and MAFG per bound element and CREBBP
only on productive sites. Reserve at most 0.001 U background weight.
"""
from cellmodel import Component, Quantity, Stock, U
from runs import accessibility as ac, protein_turnover as pt
from runs.acetylation import crebbp
from runs.contributions import l07_chd6 as n, l10_pgls as p
from runs.contributions.l07_mafg import pair
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.contributions import transcription as tx, translation as tr
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus


class G6pdElement(n.NqoSite):
    source = (
        "Reactome R-HSA-9761812, PMID 22789539. Assume NQO1-like "
        "accessibility and 1/(U T) binding with 2 T residence. "
        "Resolve CREBBP recruitment after promoter capture, leaving "
        "acetylation of NFE2L2 to existing p300 activity."
    )


class G6pdOutput(n.NqoOutput):
    source = (
        "Borrow NQO1 Pol II fraction and rapid RNA processing. "
        "Reuse fractional induction of the sole l10_pgls supply "
        "up to twofold with assumed 0.001 U mRNA midpoint. Effective "
        "supply includes translation, folding, cofactor and assembly. "
        "K403-acetylated recovery remains a separate input."
    )


site, occupied, productive = (
    cell.stock(nucleus, name, U) for name in
    ("g6pd_are", "g6pd_nrf2_mafg", "g6pd_nrf2_mafg_crebbp")
)
message = cell.stock(cytosol, "g6pd_inducible_mrna", U)
inactive = cell.stock(cytosol, "g6pd_inactive_mrna", U)
supply, = (item for item in p.parts if isinstance(item, pt.Synthesis) and item.protein.key == p.g6pd.key)
parts: tuple[Component, ...] = (
    G6pdElement(free=pair, vacant=site, bound=occupied, opened=ac.opened, closed=ac.closed),
    RemodelerAccess(pool=occupied).named("g6pd_are_access"),
    n.NqoContact(reader=crebbp, free=occupied, bound=productive).named("g6pd_crebbp"),
    G6pdOutput(productive=ac.productive, actb=tx.actb_available, aldh2=tx.aldh2_available,
               available=productive, message=message),
    tr.MessageDecay(message=message, inactive=inactive).named("g6pd_decay"),
    n.NqoSupply(supply=supply.produce, message=message).named("g6pd_induction"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (site, occupied, productive, message, inactive)}
