"""An initial post-mitotic Ser67-phosphorylated ENSA cohort competes
for the shared B55 pool. Compare AP2 recovery and early membrane entry
through GAPVD1 at matched phosphatase supply and different ENSA loads.
Include held in both protein totals. Each turnover releases one bound
phosphate as Pi. No continuing Greatwall input during exit.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l04_phax import pp2a
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_nak import phosphate_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class EndosulfineOccupancy(Component):
    source = (
        "O43768 R-HSA-2430535, doi:10.7554/eLife.01695 purified "
        "B55 phosphatase and Greatwall-marked Endos, tight binding "
        "and slow dephosphorylation. Transfer qualitative ordering "
        "to human ENSA and the B55-sensitive soluble PP2A pool used "
        "by PABIR1. No B55 isoform specificity inferred. Model "
        "10-fold faster capture and 10-fold slower escape than "
        "PABIR1, turnover at 0.1/T for a prolonged bound interval. "
        "Effective Km 0.015 U illustrative without nM calibration. "
        "Water buffered. Keep PP2A supply and loss in l04_phax."
    )
    enzyme: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    complex: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    association = parameter(10 / (U * T), nonnegative=True)
    escape = parameter(0.05 / T, nonnegative=True)
    turnover = parameter(0.1 / T, nonnegative=True)
    bind = cycle(rate=association * enzyme * substrate,
                 per_cycle=[move(1, enzyme, complex), spend(1, substrate)])
    release = cycle(rate=escape * complex,
                    per_cycle=[move(1, complex, enzyme), form(1, substrate)])
    hydrolyze = cycle(rate=turnover * complex,
                      per_cycle=[move(1, complex, enzyme), form(1, product), form(1, pi)],
                      publish_extent=True)


marked = cell.stock(cytosol, "ensa_p_s67", U)
held = cell.stock(cytosol, "b55_ensa_p_s67", U)
free = cell.stock(cytosol, "dephosphorylated_ensa", U)
parts: tuple[Component, ...] = (
    Access(pool=held).named("b55_ensa_access"),
    EndosulfineOccupancy(enzyme=pp2a, substrate=marked, complex=held, product=free, pi=phosphate_c),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (marked, held, free)}
