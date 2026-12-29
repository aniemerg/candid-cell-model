"""Compare syntaxin availability to SNAP23 and SNAP25 at matched
tomosyn-2 input in a coexpressing secretory cell. Count one STXBP5L
and one cognate syntaxin per contact. No additional granule release.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l01_ska2 import SkaPairing
from runs.contributions.l09_turnover import Access
from runs.contributions.l11_snap23 import syntaxin as four
from runs.contributions.l11_zdhhc17 import syntaxin as one
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class SyntaxinClamp(SkaPairing):
    source = (
        "Q9Y2K9 PMID 21998599 recombinant syntaxin-1A and syntaxin-4 "
        "binding, insulin-secreting cell evidence for inhibition. "
        "Assume a common surface-accessible STXBP5L pool and exclusive "
        "occupancy before productive pairing. Use equal 1/(U T) capture "
        "and 0.5/T release with no SNARE fusion by occupied syntaxin."
    )


free, held1, held4 = (cell.stock(cytosol, name, U) for name in (
    "available_stxbp5l", "stxbp5l_stx1a", "stxbp5l_stx4"))
parts: tuple[Component, ...] = (
    SyntaxinClamp(first=free, second=one, pair=held1).named("tomosyn2_stx1a"),
    SyntaxinClamp(first=free, second=four, pair=held4).named("tomosyn2_stx4"),
    Access(pool=free).named("tomosyn2_access"),
    synthesis(free, 0 * U / T, source="Optional tomosyn-2 delivery."),
    degradation(free, 0.1 / T, source="PMID 25002582 beta-cell turnover varies with glucose. "
                "Assume fixed basal conditions and 10 T free lifetime over a binding pulse."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (free, held1, held4)}
