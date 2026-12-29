"""Reactome R-HSA-9033240 and R-HSA-9033238. ACAA1 is a PTS2 client of PEX7 and
the long PEX5 isoform (doi:10.1038/s41436-019-0713-9). Cargo release
precedes receptor ubiquitination (PMID 24865970). Keep recovered
PEX5L separate from PEX5 of unspecified isoform to preserve specificity.

Count active ACAA1 in subunit equivalents, absorbing processing and
rapid assembly into delivery. Only imported material replenishes
l08_acot4 thiolase. For sustained import supply charged donor packages
and PEX26. Count membrane sites in available, cargo-docked, occupied, E2-bound,
tagged and motor-bound forms across both receptor routes.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l08_acot4 import acaa1
from runs.contributions.l08_pex5 import available, usp9x
from runs.contributions.l08_pex5l_tag import occupied
from runs.contributions.l08_pex7 import long_conjugate, pex7
from runs.contributions.l09_uba6 import ubiquitin
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis


class ThiolaseImport(Component):
    source = (
        "Assume stable productive encounters and rapid maturation after "
        "docking. Borrow 1 T unit-input scale from PEX19 delivery and "
        "USP9X cleavage from the untyped receptor branch (PMID 22371489). "
        "Track a closed cohort of import receptors."
    )
    precursor: Stock = reads_amount(U)
    receptor: Stock = reads_amount(U)
    loaded: Stock = reads_amount(U)
    long: Stock = reads_amount(U)
    competent: Stock = reads_amount(U)
    docked: Stock = reads_amount(U)
    vacant: Stock = reads_amount(U)
    occupied: Stock = reads_amount(U)
    mature: Stock = reads_amount(U)
    dub: Stock = reads_amount(U)
    tagged: Stock = reads_amount(U)
    ub: Stock = reads_amount(U)
    capture = parameter(1 / (U * T), nonnegative=True)
    recruitment = parameter(1 / (U * T), nonnegative=True)
    docking = parameter(1 / (U * T), nonnegative=True)
    # Assume one T at the translocation module before matrix release.
    import_rate = parameter(1 / T, nonnegative=True)
    cleavage = parameter(1 / (U * T), nonnegative=True)
    load = cycle(rate=capture * precursor * receptor,
                 per_cycle=[move(1, precursor, loaded), spend(1, receptor)])
    recruit = cycle(rate=recruitment * loaded * long,
                    per_cycle=[move(1, loaded, competent), spend(1, long)], publish_extent=True)
    dock = cycle(rate=docking * competent * vacant,
                 per_cycle=[move(1, competent, docked), spend(1, vacant)], publish_extent=True)
    deliver = cycle(rate=import_rate * docked,
                    per_cycle=[move(1, docked, occupied), form(1, mature)], publish_extent=True)
    recover = cycle(rate=cleavage * dub * tagged,
                    per_cycle=[move(1, tagged, long), form(1, ub)], publish_extent=True)


precursor, loaded, pex5l, competent = (
    cell.stock(cytosol, name, U) for name in
    ("acaa1_precursor", "pex7_acaa1", "pts2_pex5l", "pex5l_pex7_acaa1")
)
docked = cell.stock(cytosol, "acaa1_pex5l_pex7_on_site", U)
route = ThiolaseImport(docked=docked, precursor=precursor, receptor=pex7, loaded=loaded, long=pex5l,
                       competent=competent, vacant=available, occupied=occupied, mature=acaa1,
                       dub=usp9x, tagged=long_conjugate, ub=ubiquitin)
supply = synthesis(precursor, 0.05 * U / T, source="Move prior mature ACAA1 supply to the precursor.")
parts: tuple[Component, ...] = (route, supply)
# Initial free sites permit a first cohort even before PEX26 delivery.
start: dict[Stock, Quantity] = {docked: 0 * U, precursor: 0 * U, loaded: 0 * U, pex5l: 1 * U, competent: 0 * U}
