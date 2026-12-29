"""P40121, PMC2196452. Ca-sensitive CapG binding at barbed ends
is reversible and does not require severing. Treat calcium as a rapid
regulatory signal in the dilute CapG limit. One terminal ACTB contact
is protected per cap, a bookkeeping footprint. Supply optional extra
barbed ends on existing filaments beyond the background growth route.
No new filaments, pointed-end protection or nucleation assigned here.

At fixed end capacity and calcium compare monomer return to polymer
with and without CapG. Count each capped unit as one existing polymer
subunit, one CapG and one end. Uncapping returns polymer directly.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, move, parameter, reads_amount, spend
from runs.contributions.destinations import filament
from runs.contributions.l01_cardiac import calcium
from runs.expression_inventory import actb_protein, cytosol
from runs.nuclear_inventory import cell


class BarbedEndControl(Component):
    source = __doc__
    protein: Stock = reads_amount(U)
    vacant: Stock = reads_amount(U)
    occupied: Stock = reads_amount(U)
    calcium: Stock = reads_amount(U)
    monomer: Stock = reads_amount(U)
    polymer: Stock = reads_amount(U)
    # Borrow TMOD2 unit-scale association and 4 T dwell at high Ca.
    # Assume 1 T dwell at low Ca and 1 U half response. At unit
    # vacancy and polymer match basal ACTB incorporation of 0.6/T.
    association = parameter(1 / (U * U * T), nonnegative=True)
    off = parameter(0.25 / T, nonnegative=True)
    growth = parameter(0.6 / (U * U * T), nonnegative=True)
    half = parameter(1 * U, within=(0.001, 1000))
    _saturation = calcium / (calcium + half)
    cap = cycle(rate=association * vacant * protein * polymer * _saturation,
                per_cycle=[move(1, vacant, occupied), spend(1, polymer), spend(1, protein)], publish_extent=True)
    uncap = cycle(rate=off * occupied * (4 - 3 * _saturation),
                  per_cycle=[move(1, occupied, vacant), form(1, polymer), form(1, protein)])
    elongate = flow(source=monomer, target=polymer, rate=growth * vacant * polymer * monomer,
                    publish_total=True)


free = cell.stock(cytosol, "available_capg", U)
vacant = cell.stock(cytosol, "extra_barbed_end_capacity", U)
occupied = cell.stock(cytosol, "capg_terminal_actb", U)
parts: tuple[Component, ...] = (
    BarbedEndControl(protein=free, vacant=vacant, occupied=occupied, calcium=calcium,
                     monomer=actb_protein, polymer=filament),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (free, vacant, occupied)}
