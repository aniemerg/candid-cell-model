"""Competing early capture of a Pol I precursor by a UTP-A-led set.

CPX-2450 Description, unresolved multiplicities. Yeast RNA cross-linking
(doi:10.1038/ncomms12090) supports early spacer capture. Human SSU structures
(PMID 34516797) motivate delivery to pre-A1. Transfer only the ordering.
Resolve a slower path alongside the existing lumped capture. Reserve the
entire processing set at first contact, with its UTP-A accessible before
the other modules engage. One RNA and one set remain in the intermediate
until handoff. No additional stock of free UTP-A is implied. Later A1 cleavage,
remodeling and set recovery retain their existing owners.

R-HSA-6791227 supports early spacer cleavage on SSU processome-bound
47S requiring MTR4 and UTP-A. Model a separate nucleolar MTR4 pool
outside NEXT and PAXT. Endonuclease identities remain unresolved.
Count one paired set of upstream 5-prime spacer pieces and one distal
3-prime spacer per processed precursor. These exclude the later A1
fragment in l04_zcchc7. Include both bound stages in SSU balances.

Assume comparable encounter rates for both paths and a 1 T mean docking
delay like the following cleavage. Both share the precursor allocation
from l06_utp20. At zero early capture the original direct path remains.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, parameter, proportional, reads_amount, share, spend
from runs.contributions import l05_processome as ssu, l07_sl1 as pol
from runs.protein_turnover import synthesis, degradation
from runs.nuclear_inventory import cell, nucleus


class SpacerCapture(Component):
    source = "CPX-2450. Use nuclear pre-rRNA as proxy for accessible nascent substrate."
    precursor: Stock = reads_amount(U)
    available: Stock = reads_amount(U)
    intermediate: Stock = reads_amount(U)
    helicase: Stock = reads_amount(U)
    processed: Stock = reads_amount(U)
    upstream: Stock = reads_amount(U)
    distal: Stock = reads_amount(U)
    assembled: Stock = reads_amount(U)
    ceiling = parameter(2 / T, nonnegative=True)
    allocation = share(available, capacity=ceiling * available, grant=proportional)
    association = parameter(2 / (U * T), nonnegative=True)
    docking = parameter(1 / T, nonnegative=True)
    capture = cycle(
        rate=association * precursor * available,
        per_cycle=[spend(1, precursor), spend(1, available), form(1, intermediate)],
        publish_extent=True,
    )
    # Assume 1 T for the combined early incisions at unit MTR4,
    # including other UTP factors with helicase work buffered.
    cleavage = parameter(1 / (U * T), nonnegative=True)
    excise = cycle(rate=cleavage * intermediate * helicase,
                   per_cycle=[spend(1, intermediate), form(1, processed),
                              form(1, upstream), form(1, distal)], publish_extent=True)
    deliver = flow(
        source=processed, target=assembled, rate=docking * processed, publish_total=True,
    )


mtr4 = cell.stock(nucleus, "available_nucleolar_mtr4", U)
processed = cell.stock(nucleus, "utpa_bound_45s", U)
upstream = cell.stock(nucleus, "early_5ets_fragment_sets", U)
distal = cell.stock(nucleus, "site02_3ets_fragment", U)
captured = cell.stock(nucleus, "utpa_spacer_capture", U)
capture = SpacerCapture(
    helicase=mtr4, processed=processed, upstream=upstream, distal=distal,
    precursor=pol.pre_rrna, available=ssu.available, intermediate=captured, assembled=ssu.pre,
)
parts: tuple[Component, ...] = (
    capture,
    synthesis(mtr4, 0.1 * U / T, source="Assume balanced nucleolar MTR4 entry."),
    degradation(mtr4, 0.1 / T, source="Borrow 10 T NEXT lifetime."),
)
start: dict[Stock, Quantity] = {captured: 0 * U, mtr4: 1 * U, processed: 0 * U, upstream: 0 * U, distal: 0 * U}
