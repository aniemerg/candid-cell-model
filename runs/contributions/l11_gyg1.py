"""An optional cohort of new glycogenin primers shares UDP-glucose with GYS1.

The pre-existing GYS1 complexes remain responsible for bulk elongation.
Track the first extension of each new primer separately. Count glucosyl
residues on the new cohort as first + 8 * primed + 9 * extended.
"""

from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, move, parameter, proportional, reads_amount, share,
)
from runs.contributions.l02_glycan import udp
from runs.contributions.l10_glycogen import complex_gys1, udp_glucose
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class PrimerFormation(Component):
    source = (
        "P46976 row 276765 EXP. NCBI Bookshelf NBK20695, Fig 13.1 "
        "muscle glycogen model motivates eight residues within the GO "
        "5-13 range. One self transfer followed by a pooled seven-addition "
        "step at the same assumed residue rate, with water and Mn buffered. "
        "The active protein remains covalently attached. Borrow l10_glycogen "
        "0.5/(U T) GYS1 activity for the first extension, assuming scarce "
        "new ends use spare capacity without sequestering synthase."
    )
    bare: Stock = reads_amount(U)
    first: Stock = reads_amount(U)
    primed: Stock = reads_amount(U)
    extended: Stock = reads_amount(U)
    synthase: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    released: Stock = reads_amount(U)
    transfer = parameter(1 / (U * T), nonnegative=True)
    elongation = parameter(0.5 / (U * U * T), nonnegative=True)
    ceiling = parameter(2 / T, nonnegative=True)
    access = share(bare, capacity=ceiling * bare, grant=proportional)
    initiate = cycle(
        rate=transfer * bare * donor,
        per_cycle=[move(1, bare, first), move(1, donor, released)],
    )
    complete = cycle(
        rate=transfer * first * donor / 7,
        per_cycle=[move(1, first, primed), move(7, donor, released)], publish_extent=True,
    )
    extend = cycle(
        rate=elongation * synthase * primed * donor,
        per_cycle=[move(1, primed, extended), move(1, donor, released)], publish_extent=True,
    )


bare = cell.stock(cytosol, "unprimed_gyg1", U)
first = cell.stock(cytosol, "gyg1_glc1", U)
primed = cell.stock(cytosol, "gyg1_glc8", U)
extended = cell.stock(cytosol, "gyg1_first_extension", U)
priming = PrimerFormation(
    bare=bare, first=first, primed=primed, extended=extended,
    synthase=complex_gys1, donor=udp_glucose, released=udp,
)
supply = synthesis(bare, 0 * U / T, source="Optional free glycogenin pulse outside existing complexes.")
loss = degradation(bare, 0.2 / T, source="Borrow 5 T lifetime for bare enzyme, protect primed forms.")
parts: tuple[Component, ...] = (priming, supply, loss)
start: dict[Stock, Quantity] = {s: 0 * U for s in (bare, first, primed, extended)}
