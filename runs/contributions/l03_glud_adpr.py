"""Reactome R-HSA-5688276. Matrix GLUD1 modification sensitivity case.

Haigis et al., Cell 126 (2006) 941-954, insulinoma and mouse beta
cells, support inhibitory transfer. Human magnitude, acceptor identity
and direct transfer efficiency remain uncertain (PMID 17715127).
Leave this context disabled by default. The l05_sirt4 thiol tracer
excludes this specific target. No linkage-specific repair is inferred.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, proportional, reads_amount, share, spend
from runs.contributions.l03_oxidation import nad
from runs.contributions.l05_sirt4 import enzyme, nam
from runs.contributions.l10_glud1 import active, retirement
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation


class GludTransfer(Component):
    source = (
        "Assume one inhibitory ADP-ribose per GLUD1 activity unit, "
        "without assigning a residue or hexamer occupancy. Borrow "
        "the exploratory SIRT4 transfer scale of 0.01/T at unit "
        "SIRT4 and NAD in a fully permissive beta-cell context. "
        "Free exits capped at 2/T as for the existing PDC branch."
    )
    writer: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    oxidase: Stock = reads_amount(U)
    inhibited: Stock = reads_amount(U)
    nicotinamide: Stock = reads_amount(U)
    permissive = parameter(0.0, within=(0, 1))
    activity = parameter(0.01 / (U * U * T), nonnegative=True)
    ceiling = parameter(2 / T, nonnegative=True)
    access = share(oxidase, capacity=ceiling * oxidase, grant=proportional)
    transfer = cycle(
        rate=permissive * activity * writer * donor * oxidase,
        per_cycle=[spend(1, donor), spend(1, oxidase),
                   form(1, inhibited), form(1, nicotinamide)], publish_extent=True,
    )


inhibited = cell.stock(matrix, "adpr_glud1", U)
transfer = GludTransfer(writer=enzyme, donor=nad, oxidase=active, inhibited=inhibited,
                        nicotinamide=nam)
# Preserve the existing total protein turnover. NAD cleaved here makes
# nicotinamide, while the remaining active GLUD1 still generates NADH.
parts: tuple[Component, ...] = (
    transfer,
    degradation(inhibited, retirement, source="Retire marked GLUD1 with its adduct at the free rate."),
)
start: dict[Stock, Quantity] = {inhibited: 0 * U}
