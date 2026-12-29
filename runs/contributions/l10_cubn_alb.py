"""Conditional proximal tubule pulse. Hold filtered GC:25(OH)D
fixed and vary filtered albumin, separate from plasma albumin.
Compare vitamin delivery through both existing uptake routes. Count
one albumin in each state, one Cubam per loaded, joint and coated
carrier and one LRP2 per joint and coated carrier. Only coated
retains DAB2. Stop before lysosomal proteolysis.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l09_cubam_gc import RenalCarriage, cub, meg, lysosome
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class AlbuminCarriage(RenalCarriage):
    source = (
        "O60494 PMID 11012887 albumin uptake and receptor colocalization "
        "in opossum proximal tubule cells. Transfer joint route to human "
        "conditionally. Assume Cubam capture before megalin recruitment "
        "and one cargo per AMN:CUBN trimer unit. Borrow GC rates 1/(U T) "
        "for encounters, 0.5/T for escape and 1/T for transit. Exclude "
        "fluid-phase uptake and transcytosis from this selected fraction."
    )


filtered, loaded, joint, coated, inside = states = tuple(cell.stock(cytosol, name, U) for name in (
    "filtered_albumin", "cubam_albumin", "lrp2_cubam_albumin",
    "pit_lrp2_cubam_albumin", "endosomal_filtered_albumin",
))
lumen = cell.stock(lysosome, "lysosomal_filtered_albumin", U)
parts: tuple[Component, ...] = (
    AlbuminCarriage(receptor=cub.surface, cargo=filtered, loaded=loaded,
                    partner=meg.surface, joint=joint, coated=coated, pit=cub.pit,
                    cub_return=cub.internal, meg_return=meg.returning, inside=inside, lumen=lumen),
    Access(pool=loaded).named("cubam_albumin_access"),
    Access(pool=joint).named("lrp2_cubam_albumin_access"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (*states, lumen)}
