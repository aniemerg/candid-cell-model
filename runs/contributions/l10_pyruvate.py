"""One finite phosphoenolpyruvate cohort competes with exchange for ADP."""

from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, form, parameter, proportional,
    reads_amount, share, spend,
)
from runs.contributions.l10_exchange import adp_c, atp_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class PyruvateKinase(Component):
    source = (
        "R03 P30613 GO:0004743 (EXP 234641,234643), cytosol GO:0005829 "
        "(TAS 234663-4). Assume PKLR is present in this illustrative cell, "
        "buffered protons and forward turnover only. No upstream glycolysis "
        "or tissue-specific activity is inferred."
    )
    donor: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    activity = parameter(0.3 / (U * T), nonnegative=True)
    transfer = cycle(
        rate=activity * donor * adp,
        per_cycle=[spend(1, donor), spend(1, adp), form(1, product), form(1, atp)],
        publish_extent=True,
    )


class CytosolicADPAccess(Component):
    source = "Split synthetic ADP turnover capacity in proportion to requests."
    available: Stock = reads_amount(U)
    capacity = parameter(1 / T, nonnegative=True)
    sharing = share(available, capacity=capacity * available, grant=proportional)


pep = cell.stock(cytosol, "phosphoenolpyruvate", U)
pyruvate = cell.stock(cytosol, "pyruvate", U)
kinase = PyruvateKinase(donor=pep, product=pyruvate, adp=adp_c, atp=atp_c)
access = CytosolicADPAccess(available=adp_c)
parts: tuple[Component, ...] = (access, kinase)
# Synthetic pulse, no preexisting product in this cohort. Rates above are illustrative.
start: dict[Stock, Quantity] = {pep: 2 * U, pyruvate: 0 * U}
