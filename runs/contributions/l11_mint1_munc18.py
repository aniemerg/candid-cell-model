"""CASK:Mint1 cores tether Munc18-1 and speed SNARE templating at release sites.

With matched terminal Munc18-1, syntaxin-1, VAMP2 and SNAP25 vary
CASK:Mint1 cores and compare templates, assembled SNARE bundles and
the calcium and SYT1 gated fusion and transmitter release that read
them. Cores held on Munc18-1 are not available to LIN7, neurexin or
caskin. Count one core and one Munc18-1 in each tethered state and
one syntaxin-1 and VAMP2 more in its template. Silent without both
pulses. Implemented, not exercised.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l01_ska2 import SkaPairing
from runs.contributions.l08_lin7b import core
from runs.contributions.l09_turnover import Access
from runs.contributions.l11_stx1a import Templating, sm
from runs.contributions.l11_zdhhc17 import assembled, available, syntaxin, terminal
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class MintMuncTether(SkaPairing):
    source = (
        "R-HSA-380574 with Q02410 APBA1, O14936 CASK and O14910 LIN7A as "
        "positive regulators of vesicle docking and priming. "
        "PMID 9701566 CASK, Mint1 and Veli form a tripartite complex "
        "in brain and Mint1 also binds Munc18-1. PMID 17989281, "
        "PMID 15935055 and PMID 18617632 event references. Bind the "
        "existing CASK:Mint1 core to terminal Munc18-1 one to one at "
        "an assumed 1/(U T) with 2 T residence. LIN7 is not needed for "
        "this contact and is left to l08_lin7a and l08_lin7b. "
        "PMID 35579278 EV2 Table 3 row 2142 estimates 2.78e4 LIN7A "
        "copies per hepatocyte and PMID 29449567 Data 2 row 673 gives "
        "CASK half-lives near 98 h there, neither mapped to U or T."
    )


class TetheredTemplating(Templating):
    source = (
        "Borrow the l11_stx1a Munc18-1 template route for tethered "
        "Munc18-1, with the core kept through alignment and zippering. "
        "Assume twofold faster alignment at the release site, "
        "2/(U² T), as the sign of the annotated regulation. The size "
        "of the effect of Mint loss on release is not transferred. "
        "The route feeds the one terminal SNARE bundle used by every "
        "transmitter here. Dopamine vesicles are not a separate stock."
    )


tethered, template = states = tuple(cell.stock(cytosol, name, U) for name in (
    "cask_mint1_munc18_1", "cask_mint1_munc18_1_stx1a_vamp2"))
parts: tuple[Component, ...] = (
    MintMuncTether(first=sm, second=core, pair=tethered).named("l11b_mint1_munc18_tether"),
    # Release from the core and template alignment both draw on tethered Munc18-1.
    Access(pool=tethered).named("l11b_tethered_munc18_access"),
    TetheredTemplating(sm=tethered, stx=syntaxin, vamp=terminal, template=template, snap=available,
                       bundle=assembled, binding=2 / (U * U * T)).named("l11b_tethered_munc18_templating"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
