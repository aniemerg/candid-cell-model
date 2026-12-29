"""Ala and Ser precursor pulses compete for nuclear ADAT2–ADAT3.

R-HSA-6782311. PMID 25916855 found I34 in human precursors, increasing
during maturation, and nuclear colocalization of the two subunits.
Track the fraction edited before final maturation. This is a selected
route, with no assertion that all export requires I34. Treat A37 as
still available to ADAT1 and merge the serine cohort into the ordinary
SARS1 substrate pool after export. Other marks are unresolved.

At equal A34-Ala input vary A34-Ser. Compare I34 delivery to ADAT1 and
AARS1 charging. Each converted precursor releases one ammonia equivalent
as in l05_adat1. A later A37 conversion releases a separate equivalent.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, move, parameter, reads_amount
from runs.contributions.l05_adat1 import incoming
from runs.contributions.l10_psph import free
from runs.contributions.l12_upb1 import ammonium
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation, synthesis


class WobbleEditing(Component):
    source = (
        "Assume one shared active site with equal 1 U half-saturation "
        "and 1/T turnover for both substrates, borrowing ADAT1 time "
        "scale. Buffer water and protons. Fold other maturation into "
        "a 1 T mean delay, including export only for serine."
    )
    enzyme: Stock = reads_amount(U)
    ala: Stock = reads_amount(U)
    ser: Stock = reads_amount(U)
    ala_i: Stock = reads_amount(U)
    ser_i: Stock = reads_amount(U)
    folded: Stock = reads_amount(U)
    exported: Stock = reads_amount(U)
    nitrogen: Stock = reads_amount(U)
    turnover = parameter(1 / T, nonnegative=True)
    maturation = parameter(1 / T, nonnegative=True)
    _hazard = turnover * enzyme / (1 * U + ala + ser)
    edit_ala = cycle(rate=_hazard * ala, per_cycle=[move(1, ala, ala_i), form(1, nitrogen)], publish_extent=True)
    edit_ser = cycle(rate=_hazard * ser, per_cycle=[move(1, ser, ser_i), form(1, nitrogen)], publish_extent=True)
    fold = flow(source=ala_i, target=folded, rate=maturation * ala_i, publish_total=True)
    export = flow(source=ser_i, target=exported, rate=maturation * ser_i, publish_total=True)


active = cell.stock(nucleus, "active_adat2_adat3", U)
ala, ser, ala_i, ser_i = (cell.stock(nucleus, "precursor_trna_" + tag, U)
                          for tag in ("ala_a34", "ser_a34", "ala_i34", "ser_i34"))
reaction = WobbleEditing(enzyme=active, ala=ala, ser=ser, ala_i=ala_i, ser_i=ser_i,
                         folded=incoming, exported=free, nitrogen=ammonium)
supply = synthesis(active, 0.1 * U / T, source="Assume steady nuclear assembly at 1 U.")
loss = degradation(active, 0.1 / T, source="Borrow ADAT1 mean lifetime of 10 T.")
parts: tuple[Component, ...] = (reaction, supply, loss)
start: dict[Stock, Quantity] = {active: 1 * U, ala: 0 * U, ser: 0 * U, ala_i: 0 * U, ser_i: 0 * U}
