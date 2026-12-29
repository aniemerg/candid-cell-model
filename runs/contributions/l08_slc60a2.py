"""Q5TF39 RHEA:70571. Conditional renal NaGLT1 by similarity.
PMID 12590146 reports rat oocyte alpha-methyl-D-glucopyranoside
uptake with Km 3.7 mM and 1:1 sodium coupling. Treat this as an
explicit proxy for D-glucose at 1 mM/U. Human substrate affinity
and functional apical abundance remain unknown. No MAP17 assigned.

Compare HK1 trapping at fixed apical SGLT2 and limited glucose with
and without extra NaGLT1. Each net sugar entering moves one Na from
bath to cytosol. Neither ion nor sugar is created by the transporter.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter
from runs.contributions.l08_sglt2 import Sglt2, sodium_in, sodium_out, glucose, outside
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class NaGltOne(Sglt2):
    source = (
        "Match SGLT2 25 U sodium scale and 0.45/T turnover for comparison. "
        "Assume symmetric competition at equal volumes and zero voltage."
    )
    glucose_half = parameter(3.7 * U, within=(0.001, 1000))
    _capacity = Sglt2.turnover * Sglt2.active / (glucose_half + Sglt2.cyt + Sglt2.bath) / (
        Sglt2.sodium_half + Sglt2.ni + Sglt2.no
    )
    enter = cycle(rate=_capacity * Sglt2.no * Sglt2.bath,
                  per_cycle=[move(1, Sglt2.no, Sglt2.ni), move(1, Sglt2.bath, Sglt2.cyt)], publish_extent=True)
    leave = cycle(rate=_capacity * Sglt2.ni * Sglt2.cyt,
                  per_cycle=[move(1, Sglt2.ni, Sglt2.no), move(1, Sglt2.cyt, Sglt2.bath)], publish_extent=True)


active = cell.stock(cytosol, "apical_slc60a2", U)
route = NaGltOne(active=active, no=sodium_out, ni=sodium_in, cyt=glucose, bath=outside)
parts: tuple[Component, ...] = (
    route,
    synthesis(active, 0 * U / T, source="Optional pulse in mature carrier equivalents."),
    degradation(active, 0.1 / T, source="Borrow SGLT2 10 T residence."),
)
start: dict[Stock, Quantity] = {active: 0 * U}
