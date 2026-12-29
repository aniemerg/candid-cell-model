"""Q16595 RHEA:11148. Optional assembled mitochondrial frataxin.

PMID 15641778 reports ferroxidase activity of purified assembled
human frataxin, distinct from the monomer. Applicability and storage
capacity in the cell are unresolved. Exclude the FXN already in
NIAUFX. Supply a finite, separate assembled cohort in four-iron
capacity units for sensitivity studies only. Oxidation fills each
unit without destroying protein. Empty plus filled stays constant
over this short pulse without import, loss or ferric remobilization.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, proportional, reads_amount, share, spend
from runs.contributions.l01_niaufx import iron
from runs.contributions.l03_tmlhe import oxygen
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell


class FerrousCapture(Component):
    source = (
        "Use the curated four Fe(II) per oxygen with buffered water "
        "and protons. Pool sequential oxidation and deposition. Assume "
        "one T mean filling at unit oxygen and 4 U iron. Share iron "
        "above 3/T to accommodate NIAUFX at the reference cysteine pool."
    )
    vacant: Stock = reads_amount(U)
    filled: Stock = reads_amount(U)
    iron: Stock = reads_amount(U)
    oxygen: Stock = reads_amount(U)
    capture = parameter(0.25 / (U * U * T), nonnegative=True)
    limit = parameter(3 / T, nonnegative=True)
    access = share(iron, capacity=limit * iron, grant=proportional)
    store = cycle(
        rate=capture * vacant * iron * oxygen,
        per_cycle=[spend(1, vacant), spend(4, iron), spend(1, oxygen), form(1, filled)],
        publish_extent=True,
    )


empty = cell.stock(matrix, "assembled_fxn_empty_four_iron_units", U)
loaded = cell.stock(matrix, "assembled_fxn_four_ferric_ions", U)
route = FerrousCapture(vacant=empty, filled=loaded, iron=iron, oxygen=oxygen)
parts: tuple[Component, ...] = (route,)
# Count four Fe per filled unit against two per newly made small cluster.
start: dict[Stock, Quantity] = {empty: 0 * U, loaded: 0 * U}
