"""Conditional U3 precursor cohort upstream of MPP10 and RRP36.
Use the same UTP3 delivered with MPP10. A completed set retains
both UTP factors during recycling. Count each precursor once.
"""
from cellmodel import Component, Quantity, Stock, U, T, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l05_mpp10 import partial
from runs.contributions.l05_utp3 import retained
from runs.contributions.l09_turnover import Access
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import synthesis, degradation


class Utp25Recruitment(Component):
    source = (
        "Q68CQ4 nucleolar localization. doi:10.1261/rna.2359810 yeast "
        "Utp25 interactions with Utp3 and Mpp10 and early processing "
        "phenotype. Transfer to a restricted human cohort as a hypothesis. "
        "Assume UTP3 first, then one UTP25, each 1 T at unit input. "
        "No ATPase or nuclease activity assigned. Assume 1/T escape "
        "before completion as in l05_utp3."
    )
    precursor: Stock = reads_amount(U)
    delivered: Stock = reads_amount(U)
    intermediate: Stock = reads_amount(U)
    protein: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    capture = parameter(1 / (U * T), nonnegative=True)
    release = parameter(1 / T, nonnegative=True)
    dock = cycle(rate=capture * precursor * delivered,
                 per_cycle=[move(1, precursor, intermediate), spend(1, delivered)])
    escape = cycle(rate=release * intermediate,
                   per_cycle=[move(1, intermediate, precursor), form(1, delivered)])
    complete = cycle(rate=capture * intermediate * protein,
                     per_cycle=[move(1, intermediate, product), spend(1, protein)], publish_extent=True)


free, precursor, intermediate = (
    cell.stock(nucleus, name, U) for name in (
        "free_utp25", "u3_precursor_before_utp3_utp25_mpp10_rrp36", "u3_precursor_before_utp25_mpp10_rrp36",
    )
)
parts: tuple[Component, ...] = (
    Utp25Recruitment(precursor=precursor, delivered=retained, intermediate=intermediate,
                     protein=free, product=partial),
    Access(pool=intermediate).named("utp3_precursor_access"),
    Access(pool=free).named("utp25_access"),
    synthesis(free, 0 * U / T, source="Optional nucleolar UTP25 supply."),
    degradation(free, 0.1 / T, source="Borrow free MPP10 lifetime."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (free, precursor, intermediate)}
