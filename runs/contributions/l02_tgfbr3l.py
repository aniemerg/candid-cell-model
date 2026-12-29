"""Gonadotrope surface pulse, optional. H3BV60 and PMID 34910520
support selective inhibin B recognition. Represent type II competition
by occluding one ActRIIA site, making the existing pair unavailable for
activin B. Carry both chains through release. This coarse pairing and
binding order are assumptions. Compare ALK7-mediated SMAD2 phosphorylation
at matched activin B, accounting for inhibin in both bound states.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l02_inha import outside
from runs.contributions.l02_integrin_ii import MatrixContact
from runs.contributions.l06_acvr1c import two
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class InhibinContact(MatrixContact):
    source = (
        "PMID 34910520. Borrow unit association 1/(U T) and release "
        "0.5/T for both contacts. No measured affinity implied."
    )


free, occupied, blocked = states = tuple(
    cell.stock(cytosol, name, U) for name in (
        "surface_tgfbr3l", "tgfbr3l_inhibin_b", "tgfbr3l_inhibin_b_actriia_pair",
    )
)
parts: tuple[Component, ...] = (
    InhibinContact(receptor=free, matrix=outside, bound=occupied).named("inhibin_b_capture"),
    InhibinContact(receptor=occupied, matrix=two, bound=blocked).named("inhibin_b_exclusion"),
    Access(pool=occupied).named("tgfbr3l_release_or_recruit"),
    Access(pool=two).named("actriia_ligand_access"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
