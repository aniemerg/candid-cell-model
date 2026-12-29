"""Two SCAP cohorts compete for ER retention and shared COPII capacity.

Preload free ER cholesterol around 1 U and er1 and er2 for a pulse. Compare each export.deliver.total to
its input. Identical kinetics imply identical fractional export for
simultaneous free pulses. Prior occupation of INSIG1 can break this
symmetry. Empty pulses do not estimate background expression.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, proportional, reads_amount, share, spend
from runs.contributions.l02_sc5d import cholesterol
from runs.contributions.l09_turnover import Access
from runs.contributions.l11_copii import Budding, free
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class ScapRetention(Component):
    source = (
        "R03 CPX-25747 and CPX-25750 Description (ECO:0005547). All (0) "
        "multiplicities unresolved. Count one INSIG site per SCAP complex "
        "as capacity units. PMID 15899885: in microsomes, sterol-dependent "
        "inhibition of SEC23/24 binding requires INSIG1. Exclude retained "
        "complexes from COPII. Assume no INSIG turnover "
        "during the pulse. High-sterol capture at unit INSIG is twice the "
        "reference COPII capture hazard, with a five-T mean residence. "
        "Both synthetic. Q12770, PMID 19041766, CHO cells. Borrow the "
        "5 mol% ER switch and approximate Hill slope four for capture of "
        "both cargos. Assume 19 U other membrane lipids so 1 U free ER "
        "cholesterol gives half capture. Rapid reversible sensing with "
        "negligible bound sterol. Keep finite SCAP in each cargo state."
    )
    sterol: Stock = reads_amount(U)
    background = parameter(19 * U, within=(0.001, 1000))
    midpoint = parameter(0.05, within=(0.001, 1))
    _fraction = sterol / (sterol + background)
    _square = _fraction * _fraction
    _half = midpoint * midpoint
    _response = _square * _square / (_square * _square + _half * _half)
    sites: Stock = reads_amount(U)
    mobile: Stock = reads_amount(U)
    retained: Stock = reads_amount(U)
    # Finite access for COPII vs retention. Above both unit-input hazards.
    ceiling = parameter(3 / T, nonnegative=True)
    allocation = share(mobile, capacity=ceiling * mobile, grant=proportional)
    capture = parameter(1.8 / (U * T), nonnegative=True)
    release = parameter(0.2 / T, nonnegative=True)
    hold = cycle(
        rate=capture * sites * mobile * _response,
        per_cycle=[spend(1, sites), spend(1, mobile), form(1, retained)],
    )
    detach = cycle(
        rate=release * retained,
        per_cycle=[spend(1, retained), form(1, sites), form(1, mobile)],
    )


class InsigAllocation(Component):
    source = "Proportional sharing at the combined unit-input demand, rounded to 4/T."
    sites: Stock = reads_amount(U)
    ceiling = parameter(4 / T, nonnegative=True)
    allocation = share(sites, capacity=ceiling * sites, grant=proportional)


insig1 = cell.stock(cytosol, "er_insig1_available", U)
er1 = cell.stock(cytosol, "er_srebf1_scap", U)
held1 = cell.stock(cytosol, "insig1_srebf1_scap", U)
loaded1 = cell.stock(cytosol, "copii_srebf1_scap", U)
outbound1 = cell.stock(cytosol, "outbound_srebf1_scap", U)
golgi1 = cell.stock(cytosol, "golgi_srebf1_scap", U)
retain1 = ScapRetention(sterol=cholesterol, sites=insig1, mobile=er1, retained=held1).named("insig1_srebf1")
export1 = Budding(
    cargo=er1, capacity=free, loaded=loaded1, outbound=outbound1, arrived=golgi1,
).named("export_srebf1")
er2 = cell.stock(cytosol, "er_srebf2_scap", U)
held2 = cell.stock(cytosol, "insig1_srebf2_scap", U)
loaded2 = cell.stock(cytosol, "copii_srebf2_scap", U)
outbound2 = cell.stock(cytosol, "outbound_srebf2_scap", U)
golgi2 = cell.stock(cytosol, "golgi_srebf2_scap", U)
retain2 = ScapRetention(sterol=cholesterol, sites=insig1, mobile=er2, retained=held2).named("insig1_srebf2")
export2 = Budding(
    cargo=er2, capacity=free, loaded=loaded2, outbound=outbound2, arrived=golgi2,
).named("export_srebf2")
parts: tuple[Component, ...] = (
    # Unanchored release in l07_srebp2 and the PAQR3 capture of
    # l11b_paqr3_srebf2 both draw on the Golgi SCAP:SREBF2 precursor,
    # as golgi_srebp1_capture does for the SREBF1 one.
    Access(pool=golgi2).named("golgi_srebf2_capture"),
InsigAllocation(sites=insig1), retain1, retain2, export1, export2)
start: dict[Stock, Quantity] = {
    insig1: 1 * U, er1: 0 * U, er2: 0 * U, held1: 0 * U, held2: 0 * U,
    loaded1: 0 * U, loaded2: 0 * U, outbound1: 0 * U, outbound2: 0 * U,
    golgi1: 0 * U, golgi2: 0 * U,
}
