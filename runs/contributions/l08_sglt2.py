"""P31639 RHEA:70571. Proximal tubule apical SGLT2-MAP17.
PMID 34880493 supports the surface heterodimer. PMID 20980548,
human SGLT2 in HEK293T cells at 37 °C, reports apparent midpoints
5 mM glucose and 25 mM Na with one Na per glucose. Borrow these
as occupancy scales at 1 mM/U for both solutes as in the SGLT4
glucose bath. The default 3 U ionic pulse is dilute on this scale.

Compare HK1 trapping and pump recovery at matched net sugar delivery
through SGLT1 versus SGLT2. Each net SGLT2 entry adds one cytosolic
glucose and Na and removes one of each from the finite bath. The
unallocated reversal ratio is linear in Na_out/Na_in.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l08_trarg1 import glucose, outside
from runs.contributions.l10_nak import sodium_in, sodium_out
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class Sglt2(Component):
    source = (
        "Assume zero voltage, equal effective volumes and symmetric "
        "competition between sides. Match SGLT4 turnover at its 3 U "
        "Na reference (0.45/T) as a synthetic maximum. Ignore leaks."
    )
    active: Stock = reads_amount(U)
    no: Stock = reads_amount(U)
    ni: Stock = reads_amount(U)
    cyt: Stock = reads_amount(U)
    bath: Stock = reads_amount(U)
    turnover = parameter(0.45 / T, nonnegative=True)
    glucose_half = parameter(5 * U, within=(0.001, 1000))
    sodium_half = parameter(25 * U, within=(0.001, 1000))
    _capacity = turnover * active / (glucose_half + cyt + bath) / (sodium_half + ni + no)
    enter = cycle(rate=_capacity * no * bath,
                  per_cycle=[move(1, no, ni), move(1, bath, cyt)], publish_extent=True)
    leave = cycle(rate=_capacity * ni * cyt,
                  per_cycle=[move(1, ni, no), move(1, cyt, bath)], publish_extent=True)


active = cell.stock(cytosol, "apical_sglt2_map17", U)
route = Sglt2(active=active, no=sodium_out, ni=sodium_in, cyt=glucose, bath=outside)
parts: tuple[Component, ...] = (
    route,
    synthesis(active, 0 * U / T, source="Optional pulse of 1:1 assembled complexes."),
    degradation(active, 0.1 / T, source="Borrow SGLT1 10 T residence."),
)
start: dict[Stock, Quantity] = {active: 0 * U}
