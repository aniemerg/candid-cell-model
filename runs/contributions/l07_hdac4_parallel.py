"""R-HSA-4615987, PMID 12032081. Alternative HDAC4 K559 conjugates.

Assume the pore-accessible HDAC4 fraction can receive a single SUMO1,
SUMO2 or SUMO3. Borrow the same modest increase in MEF2-associated
repression from l07_hdac4_sumo. No paralog-specific potency assumed.
Only unbound conjugates are available to the shared pore isopeptidase.
No inference of pore enzyme abundance from structural NUP copy numbers.

In the SLC2A4 cohort compare SUMO2 and SUMO3 input at equal RanBP2.
Increased HDAC4 retention draws on the same SMRT-HDAC3 pool and
releases one acetate per K27 hydrolysis. Sum both forms of each
conjugate toward its original paralog and HDAC4. Editing returns
the corresponding mature modifier for recharging.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions import l10_sumo2 as two, l10_sumo3 as three
from runs.contributions.l07_hdac4_sumo import TaggedBridge, h, ranbp2, protease, PoreSumoylation
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.nuclear_inventory import acetylated, cell, nucleus, unmarked


class Hdac4Conjugation(PoreSumoylation):
    source = "Assume SUMO1-like 1/(U² T) RanBP2 transfer and 0.5/(U T) effective pore editing."


start: dict[Stock, Quantity] = {}
parts: tuple[Component, ...] = ()
for label, pool in (("sumo2_hdac4", two), ("sumo3_hdac4", three)):
    tagged = cell.stock(nucleus, label, U)
    bound = cell.stock(nucleus, "slc2a4_" + label + "_smrt_hdac3", U)
    start.update({tagged: 0 * U, bound: 0 * U})
    parts += (
        Hdac4Conjugation(ligase=ranbp2, protease=protease, client=h.scaffold, tagged=tagged,
                         donor=pool.charged, e2=pool.free, sumo=pool.mature).named(label + "_cycle"),
        RemodelerAccess(pool=tagged).named(label + "_access"),
        TaggedBridge(scaffold=tagged, enzyme=h.pp.hdac3_p, promoter=h.glut.occupied, occupied=bound,
                     substrate=acetylated, product=unmarked, acetate=h.acetate).named(label + "_repression"),
    )
