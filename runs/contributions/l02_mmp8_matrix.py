"""P22894 collagenase-2 is a zinc metalloproteinase.
PMC5605394 Table 2 and discussion summarize preferential type I
turnover at 25 C. Retain that direction on accessible mature
II and III trimers. Reuse MMP10-dependent activation and type I
processing from l06_mmp8 with no additional enzyme input.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l06_mmp8 import active, CollagenaseTwo
from runs.contributions.l02_mmp13 import fibril, third
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class OtherFibrilCut(CollagenaseTwo):
    source = (
        "Assume half type I capture for both substrates to test "
        "preference only. Match unwinding and successive chain cuts "
        "to type I. Buffer water, zinc and calcium."
    )


parts: tuple[Component, ...] = ()
start: dict[Stock, Quantity] = {}
for label, substrate in (("ii", fibril), ("iii", third)):
    prefix = "mmp8_collagen_" + label
    bound, opened, once, twice, long, short = states = tuple(
        cell.stock(cytosol, prefix + suffix, U)
        for suffix in ("_bound", "_open", "_one", "_two", "_long", "_short")
    )
    parts += (OtherFibrilCut(enzyme=active, substrate=substrate, bound=bound, open_helix=opened,
                            once=once, twice=twice, long=long, short=short,
                            capture=0.5 / (U * T)).named(prefix),)
    start.update({s: 0 * U for s in states})
# Vary type II and compare type I cleavage and III available to MMP1.
# Count each bound stage once per enzyme and trimer. Released material
# is 0.75 long + 0.25 short, separate from pooled MMP13 fragment sets.
