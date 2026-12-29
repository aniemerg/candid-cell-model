"""MAR07587. Resolve the three GlcNAc hydrolyses of a neutral
bisected glycan after lysosomal CTBS. Select Hex B (CPX-686,
P07686). Keep HEXD outside this lysosomal cohort. Assume the two
antennae become accessible before the bisecting GlcNAc and that
Hex B accepts all three exposed ends. Human-GEM provides net
chemistry, not position-specific efficiency or cleavage order.

Compare GA2 turnover and MAN2B1 substrate arrival with extra
bisected glycoasparagine versus unbisected substrate. Count one
Hex B dimer per bound state. Each cut supplies one GlcNAc for
export. All states retain three mannoses and the reducing GlcNAc.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l02_aga_bisect import trimmed
from runs.contributions.l02_hexb_arms import HexBArmRemoval, dimer, lumen, branched, lysosome
from runs.nuclear_inventory import cell


class BisectedTrimming(HexBArmRemoval):
    source = (
        "Borrow neutral two-arm capture per accessible end and "
        "0.5 T enzyme residence. Assume water and acidity buffered."
    )


first, one, second, bare, last = states = tuple(cell.stock(lysosome, "bisected_g0_" + name, U)
    for name in ("hex_two", "one_arm", "hex_one", "no_arms", "hex_bisecting"))
parts: tuple[Component, ...] = tuple(
    BisectedTrimming(enzyme=dimer, substrate=substrate, bound=bound, residual=residual,
                     released=lumen, capture=ends/(U*T), finish=2/T).named("hex_bisected_" + label)
    for label, substrate, bound, residual, ends in (
        ("first", trimmed, first, one, 2),
        ("second", one, second, bare, 1),
        ("bisect", bare, last, branched, 1),
    )
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
