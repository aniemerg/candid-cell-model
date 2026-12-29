"""PMID 24035387. NEK2A phosphorylates LRRC45 Ser661 during mitosis,
reducing proximal centrosome localization and fiber formation. Assume
the existing mobile mitotic NEK2 cohort represents A. Restrict the
substrate to assembled proximal linker, excluding distal appendages.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share, spend
from runs.contributions.l07_nek2 import nek2
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class LinkerRelease(Component):
    source = (
        "Assume reversible capture of one kinase per accessible linker "
        "site, 1 T at unit substrate and 2 T escape. Borrow HEC1 transfer "
        "time at unit ATP. Lump detachment into catalysis and neglect "
        "reassembly during mitosis. Bound kinase unavailable to HEC1 "
        "and protected from free-pool turnover during residence."
    )
    enzyme: Stock = reads_amount(U)
    linker: Stock = reads_amount(U)
    complexed: Stock = reads_amount(U)
    released: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    limit = parameter(2 / T, nonnegative=True)
    access = share(enzyme, capacity=limit * enzyme, grant=proportional)
    exits = share(complexed, capacity=limit * complexed, grant=proportional)
    association = parameter(1 / (U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    transfer = parameter(1 / (U * T), nonnegative=True)
    bind = cycle(rate=association * enzyme * linker,
                 per_cycle=[move(1, linker, complexed), spend(1, enzyme)])
    escape = cycle(rate=off * complexed, per_cycle=[move(1, complexed, linker), form(1, enzyme)])
    modify = cycle(rate=transfer * complexed * atp,
                   per_cycle=[move(1, complexed, released), form(1, enzyme), move(1, atp, adp)],
                   publish_extent=True)


linker = cell.stock(cytosol, "proximal_linker_lrrc45", U)
bound = cell.stock(cytosol, "nek2_proximal_lrrc45", U)
released = cell.stock(cytosol, "released_lrrc45_pser661", U)
parts: tuple[Component, ...] = (
    LinkerRelease(enzyme=nek2, linker=linker, complexed=bound, released=released,
                  atp=atp_c, adp=adp_c),
)
# Compare early HEC1 marking at matched kinase with and without linker.
# Count bound toward both NEK2 and intact linker. Total LRRC45 is fixed.
start: dict[Stock, Quantity] = {linker: 0 * U, bound: 0 * U, released: 0 * U}
