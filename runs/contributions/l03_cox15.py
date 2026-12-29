"""Q7KZN9 RHEA:63388, PMID 12474143. Matrix-associated membrane
inventory. Follow heme o conversion to heme a. CO1 requires heme a
and a3 (human complex IV PDB 5Z62). Reserve two heme a equivalents
per accessory set feeding OxidaseModules. Reservation represents
availability for CO1 loading, not binding by accessory subunits.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l03_timm23_sort import extra
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class HemeAProvision(Component):
    source = (
        "RHEA:63388. Buffer water and external redox pair (two A to "
        "two AH2 per ring). Assume 1 T conversion at unit COX15 and "
        "1 T reservation at unit heme a. Two successive captures "
        "approximated by quadratic dependence in a dilute pulse."
    )
    synthase: Stock = reads_amount(U)
    precursor: Stock = reads_amount(U)
    heme: Stock = reads_amount(U)
    partners: Stock = reads_amount(U)
    ready: Stock = reads_amount(U)
    activity = parameter(1 / (U * T), nonnegative=True)
    pairing = parameter(1 / (U * U * T), nonnegative=True)
    oxidize = cycle(rate=activity * synthase * precursor,
                    per_cycle=[move(1, precursor, heme)], publish_extent=True)
    reserve = cycle(rate=pairing * partners * heme * heme,
                    per_cycle=[spend(2, heme), move(1, partners, ready)], publish_extent=True)


active = cell.stock(matrix, "active_cox15", U)
heme_o = cell.stock(matrix, "heme_o", U)
heme_a = cell.stock(matrix, "heme_a", U)
partners = cell.stock(matrix, "complex_iv_accessories_before_heme_a_reservation", U)
parts: tuple[Component, ...] = (
    HemeAProvision(synthase=active, precursor=heme_o, heme=heme_a, partners=partners, ready=extra),
    synthesis(active, 0.05 * U / T, source="Assume steady active inner membrane delivery."),
    degradation(active, 0.05 / T, source="Borrow COX20 lifetime of 20 T."),
)
# Replace pre-reserved extra sets by partners at fixed CO1 translation.
# Heme o + heme a + twice the reservation extent counts all rings.
start: dict[Stock, Quantity] = {active: 1 * U, heme_o: 0 * U, heme_a: 0 * U, partners: 0 * U}
