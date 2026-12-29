"""Compare KIAA0319 uptake and ezrin retention across neuronal L1CAM pulses.

Count L1CAM in surface, anchored, captured and internal states. Anchored
retains the full phospho-ezrin, PIP2 and polymer unit. Captured retains
one AP2 neck until escape or scission. Stop before L1CAM recycling.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l01_ezrin import tether
from runs.contributions.l01_ska2 import SkaPairing
from runs.contributions.l08_ap1b import lattice
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_cyclase import gtp, gdp
from runs.contributions.l10_nak import phosphate_c
from runs.contributions.l11_aak1 import neck, bud, amph, dynamin, membrane
from runs.contributions.l11_gapvd1 import coated
from runs.contributions.l11_kiaa0319 import DirectSelection
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class L1Anchor(SkaPairing):
    source = (
        "PMID 18321067 neuronal tail and ezrin binding in vitro. Lump "
        "multiple motifs into one effective contact inaccessible to AP2 "
        "while engaged. Borrow ezrin tether 1/(U T) and 0.5/T exchange."
    )


class L1Entry(DirectSelection):
    source = (
        "PMID 9651214 rat brain AP2 association and neuronal uptake. "
        "Use neuronal splice form with accessible endocytic motif. "
        "Transfer KIAA0319 capture 1/(U T), escape 0.5/T and effective "
        "scission 1/(U^2 T) to human L1CAM."
    )


surface, anchored, captured, internal = states = tuple(
    cell.stock(cytosol, "neuronal_l1cam_" + label, U)
    for label in ("surface", "ezrin_actb", "neck", "internal")
)
parts: tuple[Component, ...] = (
    L1Anchor(first=surface, second=tether, pair=anchored),
    Access(pool=tether).named("ezrin_actb_access"),
    Access(pool=surface).named("l1cam_access"),
    L1Entry(surface=surface, pit=neck, captured=captured, internal=internal, membrane=bud,
            patch=coated, epsin=membrane, coat=lattice, adaptor=amph, team=dynamin,
            donor=gtp, released=gdp, pi=phosphate_c),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
