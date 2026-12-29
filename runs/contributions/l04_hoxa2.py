"""R-HSA-5617479. Assume rapid nuclear import after translation.
In a distinct optional osteoblast context test the direction of
miR-3960 repression observed in mouse cells (PMID 21324897).
No assumption about endogenous human guide abundance or activity
in hindbrain. Represent reversible repression on responsive messages,
with TNRC6C as a GW182 proxy. Ignore RNA loss over this short window.

Compare matched HOXA2 pulses with and without guide for nuclear
protein supply and free ribosomes. Each bound template retains
one AGO2, guide and effector. Ribosomes already committed finish.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions import l06_mir132 as risc, translation as tr
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation


class Hoxa2Target(risc.Mecp2Target):
    source = "Borrow miR-132 unit-input 1 T loading, capture and release with 0.25/T loaded guide loss."


message, engaged, guide, loaded, bound = (
    cell.stock(cytosol, name, U) for name in (
        "hoxa2_message", "hoxa2_ribosomes", "mir3960", "ago2_mir3960", "hoxa2_mir3960_tnrc6c_ago2",
    )
)
protein = cell.stock(nucleus, "available_hoxa2", U)
parts: tuple[Component, ...] = (
    Access(pool=loaded).named("mir3960_access"),
    Hoxa2Target(guide=guide, ago2=risc.ago.ago2, loaded=loaded, effector=risc.effector,
                message=message, bound=bound),
    # Match HOXA1 loading of 1/(U T) and completion of 1/T.
    tr.Translation(message=message, free=tr.free, engaged=engaged, product=protein).named("translate_hoxa2"),
    degradation(protein, 0.05 / T, source="Borrow 20 T HOXA1 lifetime."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (message, engaged, guide, loaded, bound, protein)}
