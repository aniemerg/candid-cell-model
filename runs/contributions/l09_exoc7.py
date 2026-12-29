"""Q9UPT5. PMCID PMC5971111 Fig. 4, yeast exocyst CorEx II.
Transfer pair topology to the same human SEC15B variant as
l01_exoc3. Supply the second tetramer from resolved extra subunits
before octamer assembly. Follow TC10 recruitment and GLUT4 delivery.
Count EXOC7 once in its dimer, tetramer, free and cargo-bound octamers.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l01_exoc3 import SecSixContact, ExocystCompletion, second
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class CorexTwoPair(SecSixContact):
    source = (
        "One Exo70 per Exo84 and one Sec10 per Sec15B. Borrow "
        "Sec6-Sec8 1 T unit association and 2 T residence, without "
        "assuming a difference in affinity across the two pairs."
    )


class CorexTwoJoin(ExocystCompletion):
    source = (
        "Commit one of each dimer to the second module in 1 T "
        "at unit partners, matching the first module assembly."
    )


five, six_b, seven, eight, left, right = (
    cell.stock(cytosol, name, U) for name in (
        "free_exoc5", "free_exoc6b", "free_exoc7", "free_exoc8",
        "exoc5_exoc6b", "exoc7_exoc8",
    )
)
parts: tuple[Component, ...] = (
    CorexTwoPair(first=five, second=six_b, pair=left).named("sec10_sec15b"),
    CorexTwoPair(first=seven, second=eight, pair=right).named("exo70_exo84"),
    Access(pool=left).named("sec10_sec15b_access"),
    Access(pool=right).named("exo70_exo84_access"),
    CorexTwoJoin(precursor=left, partner=right, complete=second),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (five, six_b, seven, eight, left, right)}
