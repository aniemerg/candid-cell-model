"""Compare TRMT5 release rates at equal unmodified tRNA-Phe input.
Retained product counts once each toward tRNA and TRMT5 until release.
Each transfer returns SAH, and only released product can enter TYW1.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share, spend
from runs.contributions.l05_tyw1 import substrate
from runs.contributions.l07_kmt2a import sam, sah
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class Trm5Methylation(Component):
    source = (
        "Reactome 99 R-HSA-6782859 and PMID 15248782 support human TRMT5 "
        "N1 methylation. PMID 23887145 reports a burst for human enzyme "
        "on tRNA-Cys. Borrow slow release qualitatively for cytosolic "
        "tRNA-Phe, assigning the delay to tRNA retention with rapid SAH "
        "exchange. Assume 2/T transfer at 4 U SAM and 1 U tRNA, then "
        "0.5/T release. Allow 3/T access including free enzyme loss. "
        "Use l12_tyw2 rapid nucleocytosolic SAM exchange."
    )
    free: Stock = reads_amount(U)
    precursor: Stock = reads_amount(U)
    retained: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    transfer = parameter(0.5 / (U * U * T), nonnegative=True)
    off_rate = parameter(0.5 / T, nonnegative=True)
    ceiling = parameter(3 / T, nonnegative=True)
    access = share(free, capacity=ceiling * free, grant=proportional)
    methylate = cycle(rate=transfer * free * precursor * donor,
                      per_cycle=[move(1, free, retained), spend(1, precursor), move(1, donor, spent)])
    release = cycle(rate=off_rate * retained, per_cycle=[move(1, retained, free), form(1, product)],
                    publish_extent=True)


active = cell.stock(cytosol, "active_trmt5", U)
precursor = cell.stock(cytosol, "trna_phe_g37", U)
bound = cell.stock(cytosol, "trmt5_bound_m1g37_phe", U)
reaction = Trm5Methylation(free=active, precursor=precursor, retained=bound,
                           product=substrate, donor=sam, spent=sah)
supply = synthesis(active, 0.1 * U / T, source="Assume unit idle steady abundance.")
loss = degradation(active, 0.1 / T, source="Assume free TRMT5 lifetime 10 T.")
parts: tuple[Component, ...] = (reaction, supply, loss)
start: dict[Stock, Quantity] = {active: 1 * U, precursor: 0 * U, bound: 0 * U}
