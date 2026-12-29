"""RanBP2 SUMO1 transfer changes the HDAC4 cohort available to MEF2A.

R-HSA-4615872, PMID 12032081. Assume import-competent free HDAC4
cycles past pore RanBP2. The SIK1-exported form is excluded. The
human MEF2 reporter suggests a modest SUMO-dependent repression
advantage. Represent it as faster capture of the shared SLC2A4 site
in the adipocyte scenario, without changing intrinsic HDAC3 activity.

Count both tagged forms in the HDAC4 and SUMO1 balances. Each occupied
promoter holds one additional SMRT-HDAC3 and one GEF-MEF2A footprint
out of circulation. Assume tag removal precedes export or retirement.
"""
from cellmodel import Component, Quantity, Stock, U, cycle, form, parameter, spend
from runs.contributions import l07_hdac4 as h
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.contributions.l08_hnrnpc import PoreSumoylation, protease, ranbp2
from runs.contributions.l09_arf import charged, free, released
from runs.nuclear_inventory import acetylated, cell, nucleus, unmarked


class TaggedBridge(h.HDAC4Bridge):
    source = (
        "PMID 12032081. Assume 25% faster assembly motivated by MEF2 "
        "reporter contrast. No measured rate ratio. Retain 2 T residence "
        "and shared SMRT-HDAC3 activity."
    )
    gain = parameter(1.25, nonnegative=True)
    bind = cycle(
        rate=gain * h.HDAC4Bridge.encounter * h.HDAC4Bridge.scaffold *
             h.HDAC4Bridge.enzyme * h.HDAC4Bridge.promoter,
        per_cycle=[spend(1, h.HDAC4Bridge.scaffold), spend(1, h.HDAC4Bridge.enzyme),
                   spend(1, h.HDAC4Bridge.promoter), form(1, h.HDAC4Bridge.occupied)],
    )


tagged = cell.stock(nucleus, "sumo1_hdac4", U)
bound = cell.stock(nucleus, "slc2a4_sumo1_hdac4_smrt_hdac3", U)
parts: tuple[Component, ...] = (
    PoreSumoylation(ligase=ranbp2, protease=protease, client=h.scaffold, tagged=tagged,
                    donor=charged, e2=free, sumo=released).named("ranbp2_hdac4"),
    RemodelerAccess(pool=tagged).named("sumo1_hdac4_access"),
    TaggedBridge(scaffold=tagged, enzyme=h.pp.hdac3_p, promoter=h.glut.occupied, occupied=bound,
                 substrate=acetylated, product=unmarked, acetate=h.acetate),
)
start: dict[Stock, Quantity] = {tagged: 0 * U, bound: 0 * U}
