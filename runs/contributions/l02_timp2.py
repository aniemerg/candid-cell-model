"""P16035. PMC3346077 and PMC3779175 report competitive inhibition
of the human MMP10 catalytic domain by TIMP2 with Ki 5.8 nM.
Use reversible occupancy of the free catalytic site. Do not remove
the catalytic zinc or extrapolate this affinity to other proteases.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l02_bgn import ProteoglycanRetention
from runs.contributions.l02_mmp10 import active
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class StromelysinInhibition(ProteoglycanRetention):
    source = (
        "Transfer catalytic-domain Ki to full-length free enzyme as "
        "an effective Kd. Assume local 10 nM/U and capture 1/(U T), "
        "giving release 0.58/T. One inhibitor per active site."
    )


free = cell.stock(cytosol, "extracellular_timp2", U)
held = cell.stock(cytosol, "extracellular_timp2_mmp10", U)
parts: tuple[Component, ...] = (
    StromelysinInhibition(core=free, partner=active, bound=held, off=0.58 / T),
)
# With a finite inhibitor pulse compare mobile FN cutting and gelatin
# turnover. Free plus held conserves TIMP2. Held also counts one
# MMP10 protected from free loss until dissociation.
start: dict[Stock, Quantity] = {free: 0 * U, held: 0 * U}
