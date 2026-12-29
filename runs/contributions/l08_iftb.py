"""Resolve the motor-facing interface of an additional IFT-B cohort.

Reactome R-HSA-5617820. PMID 29903877 identifies a kinesin-II interaction
with the IFT38/52/57/88 connecting tetramer. Count one preassembled B1
carrying IFT52 and IFT88, and one B2 carrying IFT38 and IFT57. Assume
remaining subunits supplied within their halves, including the B1
IFT74/81 pair. Do not draw from the separate tubulin transit cohort.

At equal basal IFT-A, KIF3 and ATP vary B2 supply. Follow l11_cplane
departure and distal delivery. One new launch slot retains one of each
half. Existing synthetic slots can represent preassembled background.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l11_cplane import slots
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class IftBJoining(Component):
    source = (
        "Assume one accessible kinesin docking opportunity per completed "
        "B1:B2 pair. Borrow the IFT-A completion rate of 1/(U T). Treat "
        "assembly as stable and launch capacity as rapidly reusable, "
        "without inferring the number of particles per train."
    )
    b1: Stock = reads_amount(U)
    b2: Stock = reads_amount(U)
    ready: Stock = reads_amount(U)
    association = parameter(1 / (U * T), nonnegative=True)
    join = cycle(rate=association * b1 * b2,
                 per_cycle=[spend(1, b1), spend(1, b2), form(1, ready)],
                 publish_extent=True)


b1 = cell.stock(cytosol, "basal_ift_b1_52_88", U)
b2 = cell.stock(cytosol, "basal_ift_b2_38_57", U)
assembly = IftBJoining(b1=b1, b2=b2, ready=slots)
parts: tuple[Component, ...] = (assembly,)
start: dict[Stock, Quantity] = {b1: 0 * U, b2: 0 * U}
