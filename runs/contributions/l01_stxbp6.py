"""In the STX1A terminal pulse vary amisyn at fixed delivered VAMP2.

Compare productive SNARE assembly and STON2 surface cargo. Both
amisyn states hold one syntaxin. Only the ternary holds one mature
SNAP25 including its palmitate. Neither draws a vesicle or feeds fusion.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l01_ska2 import SkaPairing
from runs.contributions.l09_turnover import Access
from runs.contributions.l11_zdhhc17 import available, syntaxin
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class AmisynBinding(SkaPairing):
    source = (
        "Q8NFX7 PMID 12145319 rat brain syntaxin association and "
        "in vitro SNARE assembly. Assume STX1A capture precedes SNAP25 "
        "and reversible encounter before stable zippering. Use 1/(U T) "
        "association at each step, 0.5/T escape, matching terminal "
        "selection timescales. No disassembly of mature trans complexes."
    )


free, pair, ternary = states = tuple(cell.stock(cytosol, name, U) for name in
    ("terminal_amisyn", "amisyn_stx1a", "amisyn_stx1a_snap25"))
parts: tuple[Component, ...] = (
    Access(pool=syntaxin).named("terminal_stx1_access"),
    Access(pool=available).named("terminal_snap25_access"),
    Access(pool=pair).named("amisyn_pair_access"),
    AmisynBinding(first=free, second=syntaxin, pair=pair).named("amisyn_stx"),
    AmisynBinding(first=pair, second=available, pair=ternary).named("amisyn_snap"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
