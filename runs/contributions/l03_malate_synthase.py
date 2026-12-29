"""Human-GEM MAR20111. Select the measured net reaction of
recombinant human CLYBL (PMID 24334609). Use HOGA1 glyoxylate
and PDH-accessible acetyl-CoA. No release of a free malyl-CoA
intermediate assumed. The independent thioesterase in l11_clybl
acts on free ester (PMID 40108300). Buffer Mg, water and protons.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l03_hoga1 import glyoxylate
from runs.contributions.l03_pdk4 import acetyl_coa, coa
from runs.contributions.l03_slc25a1 import malate_m
from runs.contributions.l11_clybl import active


class GlyoxylateCondensation(Component):
    source = (
        "PMID 24334609 apparent Km 3.6 mM glyoxylate and 74 µM "
        "acetyl-CoA in vitro. Preserve only the ratio with assumed "
        "1 U acetyl midpoint and independent saturation. Use 1/T "
        "limiting turnover for sensitivity. Default contribution off "
        "pending evidence for appreciable matrix flux."
    )
    enzyme: Stock = reads_amount(U)
    acceptor: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    released: Stock = reads_amount(U)
    contribution = parameter(0, nonnegative=True)
    turnover = parameter(1 / T, nonnegative=True)
    condense = cycle(
        rate=contribution * turnover * enzyme * acceptor / ((3600 / 74) * U + acceptor)
             * donor / (1 * U + donor),
        per_cycle=[move(1, donor, released), move(1, acceptor, product)], publish_extent=True,
    )


# At unit contribution each C4 malate for SLC25A1 draws one C2
# from citrate synthesis and another from transamination.
parts: tuple[Component, ...] = (
    GlyoxylateCondensation(enzyme=active, acceptor=glyoxylate, donor=acetyl_coa,
                           product=malate_m, released=coa),
)
start: dict[Stock, Quantity] = {}
