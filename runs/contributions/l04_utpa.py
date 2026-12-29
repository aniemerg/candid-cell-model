"""Competing early capture of a Pol I precursor by a UTP-A-led set.

CPX-2450 Description, unresolved multiplicities. Yeast RNA cross-linking
(doi:10.1038/ncomms12090) supports early spacer capture. Human SSU structures
(PMID 34516797) motivate delivery to pre-A1. Transfer only the ordering.
Resolve a slower path alongside the existing lumped capture. Reserve the
entire processing set at first contact, with its UTP-A accessible before
the other modules engage. One RNA and one set remain in the intermediate
until handoff. No additional stock of free UTP-A is implied. Cleavage,
remodeling and set recovery retain their existing owners.

Assume comparable encounter rates for both paths and a 1 T mean docking
delay like the following cleavage. Both share the precursor allocation
from l06_utp20. At zero early capture the original direct path remains.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, parameter, proportional, reads_amount, share, spend
from runs.contributions import l05_processome as ssu, l07_sl1 as pol
from runs.nuclear_inventory import cell, nucleus


class SpacerCapture(Component):
    source = "CPX-2450. Use nuclear pre-rRNA as proxy for accessible nascent substrate."
    precursor: Stock = reads_amount(U)
    available: Stock = reads_amount(U)
    intermediate: Stock = reads_amount(U)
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
    deliver = flow(
        source=intermediate, target=assembled, rate=docking * intermediate, publish_total=True,
    )


captured = cell.stock(nucleus, "utpa_spacer_capture", U)
capture = SpacerCapture(
    precursor=pol.pre_rrna, available=ssu.available, intermediate=captured, assembled=ssu.pre,
)
parts: tuple[Component, ...] = (capture,)
start: dict[Stock, Quantity] = {captured: 0 * U}
