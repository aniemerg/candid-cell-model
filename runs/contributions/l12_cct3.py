"""P49368, PMID 37625406. Late, labile TRiC subunits. Resolve
the two inputs to l01_cct5 ring closure for an imbalanced supply
pulse with the prepacked late pool empty. No independent CCT3 ATPase:
l12_tubulin_cct already accounts for all eight sites of a folding ring.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, proportional, reads_amount, share, spend
from runs.contributions.l01_cct5 import joined, ring
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class LateIncorporation(Component):
    source = (
        "Assume one CCT3 and CCT6A per precursor. Lump addition order "
        "without requiring a free dimer. At unit inputs match 1/T ring "
        "closure in l01_cct5. Allow up to two pool equivalents per T "
        "including closure by separately supplied sets or free loss."
    )
    precursor: Stock = reads_amount(U)
    three: Stock = reads_amount(U)
    six: Stock = reads_amount(U)
    complete: Stock = reads_amount(U)
    limit = parameter(2 / T, nonnegative=True)
    cores = share(precursor, capacity=limit * precursor, grant=proportional)
    thirds = share(three, capacity=limit * three, grant=proportional)
    sixths = share(six, capacity=limit * six, grant=proportional)
    capture = parameter(1 / (U * U * T), nonnegative=True)
    close = cycle(rate=capture * precursor * three * six,
                  per_cycle=[move(1, precursor, complete), spend(1, three), spend(1, six)],
                  publish_extent=True)


three = cell.stock(cytosol, "free_cct3", U)
six = cell.stock(cytosol, "free_cct6a", U)
assembly = LateIncorporation(precursor=joined, three=three, six=six, complete=ring)
parts: tuple[Component, ...] = (
    assembly,
    *(part for subunit in (three, six) for part in (
        synthesis(subunit, 0 * U / T, source="Optional separate late-subunit pulse."),
        degradation(subunit, 0.5 / T, source="Borrow l01_cct5 late-set 2 T lifetime."),
    )),
)
# Count each closed ring and each mature folding slot once for each chain.
start: dict[Stock, Quantity] = {three: 0 * U, six: 0 * U}
