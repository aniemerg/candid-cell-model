"""Q6IEG0 GO:0005689, PMID 18347052. U11-48K contacts U11-59K
and the minor splice site. Reduced HeLa di-snRNP under depletion
motivates a model of stable particle completion. Placement before
pairing and one copy per competent U11 are assumptions. Already
complete particles carry their own 48K and require no further payment.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l01_u12 import u11
from runs.nuclear_inventory import cell, nucleus


class U11Completion(Component):
    source = (
        "Closed nuclear pulse of preassembled U11 lacking only 48K. "
        "Retain 48K throughout pre-B activation and recycling. Borrow "
        "U11/U12 pairing coefficient to halve equal 0.1 U pools in 1 T."
    )
    precursor: Stock = reads_amount(U)
    protein: Stock = reads_amount(U)
    particle: Stock = reads_amount(U)
    assembly = parameter(10 / (U * T), nonnegative=True)
    complete = cycle(
        rate=assembly * precursor * protein,
        per_cycle=[spend(1, precursor), spend(1, protein), form(1, particle)],
        publish_extent=True,
    )


precursor = cell.stock(nucleus, "minor_u11_lacking_48k", U)
protein = cell.stock(nucleus, "free_snrnp48", U)
completion = U11Completion(precursor=precursor, protein=protein, particle=u11)
parts: tuple[Component, ...] = (completion,)
# With recognition depleted, supply 0.1 U each precursor and U12,
# and 0.05 vs 0.1 U protein. Free protein + U11 + recognition + pre-B
# tracks 48K even when the same particle supports repeated activation.
start: dict[Stock, Quantity] = {precursor: 0 * U, protein: 0 * U}
