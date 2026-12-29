"""P55011 RHEA:72395. Human NKCC1 expressed in HEK cells
(PMID 7629105). The record gives apparent external Na and K Km
19.6 and 2.68 mM. Keep illustrative ion scales because these
shared stocks lack physical volumes. Use a basolateral epithelial
pulse, treating the existing surface bath as serosal only.

Each electroneutral cycle changes substrate availability for the
Na/K pump and chloride available to channels such as BEST1. Assume
equal effective volumes. Net transport changes sign when products
of Na, K and squared chloride amounts cross.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l06_slc6a14 import chloride_in, chloride_out
from runs.contributions.l10_nak import sodium_in, sodium_out, potassium_in, potassium_out
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class ChlorideLoading(Component):
    source = (
        "Count active protomers. Use 3 U Na, 2 U K and 3 U chloride "
        "reference amounts from the shared external pools. Assume "
        "symmetric competition of fully loaded states with 1/T maximal "
        "turnover and omit partial occupancy and kinase regulation."
    )
    active: Stock = reads_amount(U)
    no: Stock = reads_amount(U)
    ni: Stock = reads_amount(U)
    ko: Stock = reads_amount(U)
    ki: Stock = reads_amount(U)
    co: Stock = reads_amount(U)
    ci: Stock = reads_amount(U)
    turnover = parameter(1 / T, nonnegative=True)
    _external = (no / (3 * U)) * (ko / (2 * U)) * (co / (3 * U)) * (co / (3 * U))
    _internal = (ni / (3 * U)) * (ki / (2 * U)) * (ci / (3 * U)) * (ci / (3 * U))
    _rate = turnover * active / (1 + _external + _internal)
    entry = cycle(rate=_rate * _external,
                  per_cycle=[move(1, no, ni), move(1, ko, ki), move(2, co, ci)], publish_extent=True)
    reversal = cycle(rate=_rate * _internal,
                     per_cycle=[move(1, ni, no), move(1, ki, ko), move(2, ci, co)], publish_extent=True)


active = cell.stock(cytosol, "basolateral_nkcc1", U)
route = ChlorideLoading(active=active, no=sodium_out, ni=sodium_in, ko=potassium_out,
                        ki=potassium_in, co=chloride_out, ci=chloride_in)
parts: tuple[Component, ...] = (
    route,
    synthesis(active, 0 * U / T, source="Pulse already active surface sites."),
    degradation(active, 0.1 / T, source="Borrow surface SLC6A14 10 T residence."),
)
start: dict[Stock, Quantity] = {active: 0 * U}
