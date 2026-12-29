"""Replace assembled tether input with matched subunits. At fixed
secretory membrane vary Sec6 and compare GLUT4 delivery and SNARE
recycling. Count Sec6 in its dimer, first tetramer, completed free
and all cargo-bound exocysts. Fusion recycles an intact octamer.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount, spend
from runs.contributions.l01_ska2 import SkaPairing
from runs.contributions.l09_turnover import Access
from runs.contributions.l11_exocyst import free
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class SecSixContact(SkaPairing):
    source = (
        "CPX-4944. Transfer yeast CorEx pairing from PMC5971111 "
        "Fig 4 to mammalian Sec6:Sec8. Assume one copy each, "
        "1/(U T) association and 0.5/T dissociation."
    )


class ExocystCompletion(Component):
    source = (
        "PMC5971111. Assume Sec3:Sec5 and Sec10:Sec15B:Exo70:Exo84 "
        "already paired. Model stable tetramer and octamer assembly "
        "at the existing 1/(U T) tethering scale."
    )
    precursor: Stock = reads_amount(U)
    partner: Stock = reads_amount(U)
    complete: Stock = reads_amount(U)
    rate = parameter(1 / (U * T), nonnegative=True)
    join = cycle(rate=rate * precursor * partner,
                 per_cycle=[move(1, precursor, complete), spend(1, partner)], publish_extent=True)


sec6, sec8, pair, other, first, second = states = tuple(cell.stock(cytosol, name, U) for name in
    ("free_exoc3", "free_exoc4", "exoc3_exoc4", "exoc1_exoc2", "exoc1_2_3_4", "exoc5_6b_7_8"))
parts: tuple[Component, ...] = (
    SecSixContact(first=sec6, second=sec8, pair=pair),
    Access(pool=pair).named("sec6_sec8_access"),
    ExocystCompletion(precursor=pair, partner=other, complete=first).named("exocyst_first"),
    ExocystCompletion(precursor=first, partner=second, complete=free).named("exocyst_octamer"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
