"""Human-GEM 2.2.0 MAR07578, P07686 and NBK1934. Select Hex B
for a neutral, degalactosylated two-arm N-glycan with one reducing
GlcNAc. Resolve two separate hydrolyses, pooling arm order. Assume
one bulky chain per dimer at a time and water in excess. Binding
temporarily removes that dimer from GA2 turnover and VAMP7 release.

Each cut supplies one GlcNAc to NAGK export. Only the doubly
trimmed product supplies l02_man2b1. Count three mannoses in all
four upstream states, and two removable GlcNAc in the first pair
of states versus one in the second. Supply substrate here instead
of an equivalent pretrimmed Man3GlcNAc pulse.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l02_man2b1 import branched
from runs.contributions.l08_zinc import lysosome
from runs.contributions.l09_acan_mmp13 import AggrecanCollagenase
from runs.contributions.l09_hexb import dimer, lumen
from runs.nuclear_inventory import cell


class HexBArmRemoval(AggrecanCollagenase):
    source = (
        "Use Hex B dilute capture at 1/(U T) per accessible arm "
        "and assume 0.5 T committed hydrolysis with dimer release."
    )


two, first, one, last = states = tuple(cell.stock(lysosome, "n2m2mn_" + name, U)
                                       for name in ("intact", "hexb_two", "one_left", "hexb_one"))
parts: tuple[Component, ...] = (
    HexBArmRemoval(enzyme=dimer, substrate=two, bound=first, residual=one, released=lumen,
                   capture=2 / (U * T), finish=2 / T).named("hexb_first_arm"),
    HexBArmRemoval(enzyme=dimer, substrate=one, bound=last, residual=branched, released=lumen,
                   finish=2 / T).named("hexb_second_arm"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
