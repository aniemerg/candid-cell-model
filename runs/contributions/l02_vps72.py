"""Q15906 PMID 26974126. Human YL1 binds and deposits H2A.Z-H2B.

Select H2AZ1 for the existing variant cohort. Extend in vitro deposition
to an exposed dimer position after ANP32E removal. No ATP-driven eviction
by free YL1. Any YL1 within SRCAP remains part of its preassembled
remainder. Supply only independent free chaperone sites here.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share, spend
from runs.contributions.l07_h2az_return import gap
from runs.contributions.l10_srcap import variant, deposited
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import synthesis, degradation


class VariantRefill(Component):
    source = (
        "Assume ANP32E-like 1/(U T) capture and 2 T residence without "
        "vacancies. Match NAP1L1 unit-input deposition and allow two "
        "reference demands per T for each competing pool."
    )
    helper: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    cargo: Stock = reads_amount(U)
    vacancy: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    limit = parameter(2 / T, nonnegative=True)
    helper_access = share(helper, capacity=limit * helper, grant=proportional)
    donor_access = share(donor, capacity=limit * donor, grant=proportional)
    cargo_access = share(cargo, capacity=limit * cargo, grant=proportional)
    gap_access = share(vacancy, capacity=limit * vacancy, grant=proportional)
    capture = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    deposition = parameter(1 / (U * T), nonnegative=True)
    bind = cycle(rate=capture * helper * donor,
                 per_cycle=[move(1, donor, cargo), spend(1, helper)])
    detach = cycle(rate=release * cargo, per_cycle=[move(1, cargo, donor), form(1, helper)])
    refill = cycle(rate=deposition * cargo * vacancy,
                   per_cycle=[move(1, cargo, product), spend(1, vacancy), form(1, helper)],
                   publish_extent=True)


free = cell.stock(nucleus, "independent_vps72", U)
held = cell.stock(nucleus, "vps72_h2az1_h2b", U)
parts: tuple[Component, ...] = (
    VariantRefill(helper=free, donor=variant, cargo=held, vacancy=gap, product=deposited),
    synthesis(free, 0 * U / T, source="Optional free YL1 pulse outside SRCAP."),
    degradation(free, 0.1 / T, source="Assume free lifetime as for NAP1L1."),
)
# Compare canonical H2A return at matched CFDP1. Include held in
# variant totals, and count vacant positions separately from histones.
start: dict[Stock, Quantity] = {free: 0 * U, held: 0 * U}
