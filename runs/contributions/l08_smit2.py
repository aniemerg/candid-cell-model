"""Q8WWX8 RHEA:72987. Human SMIT2 expressed in L6 myoblasts
(PMID 19032932), myo-inositol Km 158 µM. Assume 1 mM per external
U giving 0.158 U. Exclude D-chiro-inositol affinity. Borrow the
measurement for a compatible apical cohort with active MIOX.

Each entry supplies one myo-inositol for CDIPT incorporation or
oxygen-dependent glucuronate production and moves two sodium ions.
Count free bath and cytosolic inositol, CDIPT extent and MIOX
oxidation extent, accounting separately for IMPA-derived inositol.
"""

from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, move, parameter, proportional, reads_amount, share,
)
from runs.contributions.l05_impa1 import inositol
from runs.contributions.l10_nak import sodium_in, sodium_out
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


def symport_type(affinity: Quantity):
    class InositolSymport(Component):
        source = (
            "Assume two equivalent sodium occupancy terms with 3 U "
            "midpoint and 1/T saturated turnover as for SMVT. Short "
            "pulse with inward sodium drive and permissive voltage."
        )
        carrier: Stock = reads_amount(U)
        bath: Stock = reads_amount(U)
        product: Stock = reads_amount(U)
        no: Stock = reads_amount(U)
        ni: Stock = reads_amount(U)
        maximum = parameter(1 / T, nonnegative=True)
        km = parameter(affinity, within=(0.001, 1000))
        _na = no / (no + 3 * U)
        uptake = cycle(rate=maximum * carrier * bath / (km + bath) * _na * _na,
                       per_cycle=[move(1, bath, product), move(2, no, ni)], publish_extent=True)

    return InositolSymport


InositolSymport = symport_type(0.158 * U)


carrier = cell.stock(cytosol, "apical_smit2", U)
bath = cell.stock(cytosol, "outside_myo_inositol", U)
route = InositolSymport(carrier=carrier, bath=bath, product=inositol, no=sodium_out, ni=sodium_in)
class SharedDraw(Component):
    source = (
        "Default added so competing draws on one pool have a published split: "
        "proportional grants under two pool turnovers per T. Illustrative "
        "and replaceable. It binds only when combined demand exceeds it."
    )
    pool: Stock = reads_amount(U)
    ceiling = parameter(2 / T, nonnegative=True)
    access = share(pool, capacity=ceiling * pool, grant=proportional)


parts: tuple[Component, ...] = (
    route,
    synthesis(carrier, 0 * U / T, source="Optional pre-existing apical cohort."),
    degradation(carrier, 0.1 / T, source="Borrow SMVT 10 T mean residence."),
    SharedDraw(pool=bath).named("cytosol_outside_myo_inositol_shared_draw"),
)
start: dict[Stock, Quantity] = {carrier: 0 * U, bath: 0 * U}


from runs.contributions.l09_turnover import Access as SharedDemand

# The same finite stock now serves multiple demands.
parts = (*parts,
    SharedDemand(pool=carrier).named("bl_l08_smit2_carrier_access"),
)
