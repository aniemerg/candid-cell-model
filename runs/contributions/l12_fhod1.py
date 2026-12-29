"""Optional active FHOD1 binding capacity, in ACTB subunit equivalents.

R03 Q9Y613 rows 785566 and 785579 (IDA). Schönichen et al. 2013,
PMID 23444374, human FHOD1 in vitro, EM bundles of 5–10 filaments.
Model bundling of existing polymer. Filament counts do not specify a
subunit-to-dimer ratio. One capacity unit holds one U of polymer by
definition. The fixed cohort excludes synthesis and loss during 4 T.
Assume these bundles are inaccessible to the shared mobile track users.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.destinations import filament
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class StressFiberBinding(Component):
    source = (
        "PMID 24481812, active FHOD1 and ventral stress fibers. Lump bundle "
        "assembly and protection into one reversible association. Assume "
        "capture comparable to basal growth at unit capacity and mean "
        "residence 5 T to span most of the comparison. No measured kinetics."
    )
    tracks: Stock = reads_amount(U)
    vacant: Stock = reads_amount(U)
    occupied: Stock = reads_amount(U)
    capture = parameter(0.6 / (U * T), nonnegative=True)
    release = parameter(0.2 / T, nonnegative=True)
    bundle = cycle(
        rate=capture * tracks * vacant,
        per_cycle=[spend(1, tracks), spend(1, vacant), form(1, occupied)],
        publish_extent=True,
    )
    free = cycle(
        rate=release * occupied,
        per_cycle=[spend(1, occupied), form(1, tracks), form(1, vacant)],
        publish_extent=True,
    )


vacant = cell.stock(cytosol, "fhod1_available_capacity", U)
bundled = cell.stock(cytosol, "fhod1_bundled_actb", U)
binding = StressFiberBinding(tracks=filament, vacant=vacant, occupied=bundled)
parts: tuple[Component, ...] = (binding,)
# No added capacity in the common reference. Endogenous amount unknown.
start: dict[Stock, Quantity] = {vacant: 0 * U, bundled: 0 * U}
