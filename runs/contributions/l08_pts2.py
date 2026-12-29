"""Reactome R-HSA-9033240 and R-HSA-9033238. ACAA1 is a PTS2 client of PEX7 and
the long PEX5 isoform (doi:10.1038/s41436-019-0713-9). Cargo release
precedes receptor ubiquitination (PMID 24865970). Keep recovered
PEX5L separate from PEX5 of unspecified isoform to preserve specificity.

O00628. doi:10.1038/srep11806, in vitro mammalian prePHYH
binding. PEX7 alone binds weakly while PEX5L stabilized cargo
for ~3 h. Allow binary dissociation until PEX5L capture, then
assume stable commitment over the pulse. Apply this to ACAA1
and AGPS by analogy. No conversion of hours to T. At limiting
PEX5L compare PHYH maturation and ACAA1 supply as binary escape
varies. Return exactly one receptor and intact precursor per escape.

Count imported ACAA1 in precursor subunit equivalents. TYSND1
processing (R-HSA-9033529) precedes l08_acot4 thiolase activity. For sustained import supply charged donor packages
and PEX26. Count membrane sites in available, cargo-docked, occupied, E2-bound,
tagged and motor-bound forms across both receptor routes.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share, spend
from runs.contributions.l05_catalase import peroxisome
from runs.contributions.l08_pex5 import available
from runs.contributions.l08_pex5l_tag import occupied
from runs.contributions.l08_pex7 import pex7
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis


class ThiolaseImport(Component):
    source = (
        "Assume stable ternary encounters and matrix release after "
        "docking. Borrow 1 T unit-input scale from PEX19 delivery. "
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
    capture = parameter(1 / (U * T), nonnegative=True)
    recruitment = parameter(1 / (U * T), nonnegative=True)
    docking = parameter(1 / (U * T), nonnegative=True)
    # Assume one T at the translocation module before matrix release.
    import_rate = parameter(1 / T, nonnegative=True)
    load = cycle(rate=capture * precursor * receptor,
                 per_cycle=[move(1, precursor, loaded), spend(1, receptor)])
    # At unit PEX5L assume escape twice as frequent as commitment.
    # Share each cargo-specific binary pool at the summed unit hazards.
    escape = parameter(2 / T, nonnegative=True)
    ceiling = parameter(3 / T, nonnegative=True)
    choice = share(loaded, capacity=ceiling * loaded, grant=proportional)
    dissociate = cycle(rate=escape * loaded,
                       per_cycle=[move(1, loaded, precursor), form(1, receptor)], publish_extent=True)
    recruit = cycle(rate=recruitment * loaded * long,
                    per_cycle=[move(1, loaded, competent), spend(1, long)], publish_extent=True)
    dock = cycle(rate=docking * competent * vacant,
                 per_cycle=[move(1, competent, docked), spend(1, vacant)], publish_extent=True)
    deliver = cycle(rate=import_rate * docked,
                    per_cycle=[move(1, docked, occupied), form(1, mature)], publish_extent=True)


precursor, loaded, pex5l, competent = (
    cell.stock(cytosol, name, U) for name in
    ("acaa1_precursor", "pex7_acaa1", "pts2_pex5l", "pex5l_pex7_acaa1")
)
docked = cell.stock(cytosol, "acaa1_pex5l_pex7_on_site", U)
# Retain the shared port name for AGPS. ACAA1 still needs cleavage.
imported = cell.stock(peroxisome, "imported_pro_acaa1", U)
route = ThiolaseImport(docked=docked, precursor=precursor, receptor=pex7, loaded=loaded, long=pex5l,
                       competent=competent, vacant=available, occupied=occupied, mature=imported)
supply = synthesis(precursor, 0.05 * U / T, source="Move prior mature ACAA1 supply to the precursor.")
parts: tuple[Component, ...] = (route, supply)
# Initial free sites permit a first cohort even before PEX26 delivery.
start: dict[Stock, Quantity] = {imported: 0 * U, docked: 0 * U, precursor: 0 * U, loaded: 0 * U, pex5l: 1 * U, competent: 0 * U}
