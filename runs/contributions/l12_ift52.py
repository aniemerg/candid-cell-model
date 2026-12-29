"""Q9Y366, PMID 27466190 and PMC4210449. Transfer conserved
IFT52:46 and IFT70:52 structural contacts to human basal IFT-B1.
Use a finite 81/74/27/25/22 complement, independent of the distal
tubulin transit pulse as in l08_iftb. Leave IFT88 recruitment, B2
joining and motor departure with their existing owners.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l01_ift88 import complement
from runs.contributions.l08_iftb import IftBJoining
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class CoreJoin(IftBJoining):
    source = (
        "Assume one equivalent each, stable completion and ordered "
        "assembly with IFT46 first and IFT88 last. This order is a "
        "model choice. Borrow B1:B2 encounter rate 1/(U T) per step."
    )


ift52, ift46, ift70, rest, paired, bridge = (
    cell.stock(cytosol, name, U) for name in (
        "basal_ift52", "basal_ift46", "basal_ift70", "basal_ift81_74_27_25_22",
        "basal_ift52_46", "basal_ift70_52_46",
    )
)
parts: tuple[Component, ...] = (
    CoreJoin(b1=ift52, b2=ift46, ready=paired).named("pair_ift52_46"),
    CoreJoin(b1=paired, b2=ift70, ready=bridge).named("wrap_ift70"),
    CoreJoin(b1=bridge, b2=rest, ready=complement).named("bridge_ift_b1"),
)
# Replace preassembled complement with its constituents and vary IFT52.
# Count one IFT52 per pair, bridge, complement, B1 and completed launch
# unit including occupied sites. Follow IFT88 depletion and tip arrival.
start: dict[Stock, Quantity] = {s: 0 * U for s in (ift52, ift46, ift70, rest, paired, bridge)}
