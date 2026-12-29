"""Q8N8U9 BMPER (crossveinless-2). The step to angiogenesis is BMP4
binding, and what follows a bound dimer.

PMID 14766204: human crossveinless-2 binds BMPs and inhibits their
signalling. PMID 18787191 (human endothelial cells, GO:0002043 IDA):
BMPER controls BMP4-dependent sprouting, promoting at low and
restraining at high levels. PMID 19221194 (mouse cells): at high
BMPER to BMP4 ratio the complex is endocytosed and cleared, a trap
and sink that turns an activator into an inhibitor. No affinity or
internalization rate is mapped to U.

Coded here: secreted BMPER holds one mature BMP4 dimer from the
outside pool that CRIM1, noggin and gremlin compete for and that
assembles ALK3 receptor units. The pair can part again or be taken
up and lost together. So a held dimer is briefly unavailable and a
swallowed one is gone, and SMAD1 marking by BMP4 falls with BMPER.

Only this restraining limb appears. The promoting limb at low BMPER
needs a presentation or exchange step that is not established for
the human proteins and is not coded, so a low-dose gain cannot be
shown here and is not claimed. BMP2 and BMP6 binding are omitted.
BMPER arrival is conditional at zero. Count BMP4 dimers across the
existing forms plus held and internalized, and BMPER likewise.
"""
from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, reads_amount
from runs.contributions.l01_ska2 import SkaPairing
from runs.contributions.l02_crim1 import ligand as bmp4
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class BmperCapture(SkaPairing):
    source = (
        "Assume one BMPER per mature BMP4 dimer. Borrow the unit "
        "encounter used for noggin and gremlin with a 2 T residence, "
        "shorter than noggin's 10 T, for a regulator whose bound "
        "ligand is reported to stay exchangeable. Uncalibrated."
    )


class TrapAndSink(Component):
    source = (
        "PMID 19221194 endocytic clearance of the complex. Assume "
        "0.25/T uptake of pairs only, lysosomal loss lumped, no "
        "return of either partner. Receptor identity is not resolved."
    )
    pair: Stock = reads_amount(U)
    internalized: Stock = reads_amount(U)
    uptake = parameter(0.25 / T, nonnegative=True)
    swallow = flow(source=pair, target=internalized, rate=uptake * pair, publish_total=True)


bmper, pair, internalized = states = tuple(cell.stock(cytosol, name, U) for name in (
    "soluble_bmper", "bmper_bmp4", "internalized_bmper_bmp4",
))
parts: tuple[Component, ...] = (
    Access(pool=bmper).named("l02_bmper_access"),
    Access(pool=pair).named("l02_bmper_bmp4_access"),
    BmperCapture(first=bmper, second=bmp4, pair=pair).named("l02_bmper_bmp4_capture"),
    TrapAndSink(pair=pair, internalized=internalized).named("l02_bmper_trap_and_sink"),
    synthesis(bmper, 0 * U / T, source="Conditional endothelial BMPER secretion."),
    degradation(bmper, 0.05 / T, source="Assume a 20 T free extracellular lifetime, as for TWSG1."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
