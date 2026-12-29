"""Resolve B2 assembly using the IFT20 released from Golgi TRIP11.

Q96AJ1, PMID 26980730 supports human IFT38 participation in IFT-B.
doi:10.15252/embj.201593164 resolves IFT57/38 and IFT54/20 dimers
and interactions in a reconstituted Chlamydomonas B2 complex. Assume
one of each subunit and stable intermediates over the pulse. Model
IFT80 and IFT172 recruitment together as a matched completion set,
without requiring direct association of these two free proteins.

Supply subunits instead of preloaded B2. Compare B1 joining, kinesin
departure and distal delivery at varying IFT38 with fixed Golgi IFT20.
Count the two dimer pools separately. Each tetramer holds both dimers,
then B2 and derived launch sites retain all six partners. Include the
Golgi-bound precursor in IFT20 totals. No extra tubulin flux assigned.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l08_ift20_release import mobile
from runs.contributions.l08_iftb import IftBJoining, b2
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class PeripheralAssembly(IftBJoining):
    source = (
        "Assume rapid basal access of mobile IFT20. Borrow the B1:B2 "
        "unit association coefficient 1/(U T) at each step, matching "
        "one unit of each input per product. Assembly order inferred."
    )


ift38, ift57, ift54, pair38, pair20, core, rest = states = tuple(
    cell.stock(cytosol, name, U) for name in (
        "free_ift38", "free_ift57", "free_ift54", "ift57_38", "ift54_20",
        "ift57_38_54_20", "matched_ift80_172",
    )
)
parts: tuple[Component, ...] = (
    PeripheralAssembly(b1=ift57, b2=ift38, ready=pair38).named("ift57_38_pair"),
    PeripheralAssembly(b1=ift54, b2=mobile, ready=pair20).named("ift54_20_pair"),
    PeripheralAssembly(b1=pair38, b2=pair20, ready=core).named("ift_b2_tetramer"),
    PeripheralAssembly(b1=core, b2=rest, ready=b2).named("ift_b2_completion"),
    # One policy for the tetramer. l12_ift38_ift80 also draws on it.
    Access(pool=core).named("ift_b2_tetramer_access"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
