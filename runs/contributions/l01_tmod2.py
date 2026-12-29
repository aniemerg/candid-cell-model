"""Optional neuronal pointed-end cap. Capped patches remain polymer.

Count three ACTB per patch, one added TMOD2 and one pointed-end opportunity.
Supply free TMOD2 to the existing actin cohort. No inference of endogenous
abundance. Capping competes with l01_drebrin coating and turnover under the
shared l12_adducin allocation. Release returns polymer, never free monomer.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.destinations import filament
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class PointedEndCap(Component):
    source = (
        "R03 Q9NZR1 rows 727622 (IEA) and 727620 (TAS). PMID 25061212 "
        "models one TMOD1 contacting three actin subunits from crystal "
        "structures. Borrow the footprint for TMOD2. PMID 7798317 reports "
        "in vitro suppression of pointed-end loss with tropomyosin. Assume "
        "decorated ends only. Mask all three contacts until cap release, "
        "ignoring nucleation, barbed-end effects and filament geometry."
    )
    exposed: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    opportunities: Stock = reads_amount(U)
    capped: Stock = reads_amount(U)
    # Assume a 1 T capture time per opportunity at unit ACTB and cap
    # supply. A 4 T dwell is twice the illustrative DBN1 patch lifetime.
    # No transfer of TMOD1 affinity to neuronal kinetics.
    association = parameter(1 / (U * U * T), nonnegative=True)
    dissociation = parameter(0.25 / T, nonnegative=True)
    cap = cycle(
        rate=association * opportunities * free * exposed,
        per_cycle=[spend(1, opportunities), spend(1, free), spend(3, exposed), form(1, capped)],
        publish_extent=True,
    )
    uncap = cycle(
        rate=dissociation * capped,
        per_cycle=[spend(1, capped), form(1, opportunities), form(1, free), form(3, exposed)],
    )


free = cell.stock(cytosol, "tmod2_free", U)
opportunities = cell.stock(cytosol, "tmod2_end_capacity", U)
capped = cell.stock(cytosol, "tmod2_capped_triplets", U)
binding = PointedEndCap(exposed=filament, free=free, opportunities=opportunities, capped=capped)
parts: tuple[Component, ...] = (binding,)
# At most one terminal triplet per 100 reference subunits. Capacity
# limits simultaneous caps and does not count ends of absent filaments.
start: dict[Stock, Quantity] = {free: 0 * U, opportunities: 0.01 * U, capped: 0 * U}
