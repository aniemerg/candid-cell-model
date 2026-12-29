"""P46939, Q9HB19. PMID 19786618 reports normal human B-cell
coexpression of TAPP2, syntrophin and utrophin. Represent a candidate
PI(3,4)P2-dependent cortical attachment in this context. Use the shared
UTRN footprint. No direct integrin contact or adhesion force inferred.

Vary available TAPP2 at fixed UTRN. Compare SNX9 access to surface
lipid and available cortical ACTB. Each intermediate retains one
lipid and TAPP2. Linked adds one syntrophin, tethered also one
UTRN and fourteen existing actin subunits. Hepatocyte totals and
lifetimes do not specify local B-cell supply or exchange.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l01_utrophin import spans
from runs.contributions.l07_esbaf45 import BAF45Binding
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_inpp5k import pair
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class CorticalAssembly(BAF45Binding):
    source = (
        "Assume sequential lipid, syntrophin and coated-track contacts "
        "with reverse release. One local syntrophin opportunity, isoform "
        "unresolved. Borrow 1/(U T) capture and 2 T dwell per contact, "
        "half the 4 T UTRN span residence. No avidity fit."
    )


mobile, linker, local, linked, tethered = states = tuple(cell.stock(cytosol, name, U) for name in (
    "mobile_plekha2", "b_cell_syntrophin", "pi34p2_tapp2",
    "pi34p2_tapp2_syntrophin", "pi34p2_tapp2_syntrophin_utrn_actb14",
))
parts: tuple[Component, ...] = (
    CorticalAssembly(scaffold=pair, partner=mobile, assembled=local).named("tapp2_lipid"),
    CorticalAssembly(scaffold=local, partner=linker, assembled=linked).named("tapp2_linker"),
    CorticalAssembly(scaffold=linked, partner=spans, assembled=tethered).named("tapp2_cortex"),
    Access(pool=local).named("surface_tapp2_access"),
    Access(pool=linked).named("syntrophin_tapp2_access"),
    Access(pool=spans).named("utrn_actb14_access"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
